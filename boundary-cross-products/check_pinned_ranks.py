# SPDX-License-Identifier: MIT
"""Check inclusion couplings of comparison tables for three or more pinned ranks."""
from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from functools import cache
from itertools import combinations
from random import Random

from order_words import extensions, natural_orders


@cache
def posets(size):
    return tuple(natural_orders(size))


def inclusion_flow(later, earlier):
    """Can the two uniform conditional laws be coupled by table inclusion?"""
    later_total = sum(later.values())
    earlier_total = sum(earlier.values())
    target = later_total * earlier_total
    source = len(later) + len(earlier)
    sink = source + 1
    graph = [dict() for _ in range(sink + 1)]

    def add(u, v, capacity):
        graph[u][v] = capacity
        graph[v][u] = 0

    for i, (small, count) in enumerate(later.items()):
        add(source, i, count * earlier_total)
        for j, large in enumerate(earlier):
            if (small & ~large) == 0:
                add(i, len(later) + j, target)
    for j, count in enumerate(earlier.values()):
        add(len(later) + j, sink, count * later_total)

    sent = 0
    while sent < target:
        queue = deque([source])
        parent = {source: source}
        while queue and sink not in parent:
            u = queue.popleft()
            for v, capacity in graph[u].items():
                if capacity > 0 and v not in parent:
                    parent[v] = u
                    queue.append(v)
        if sink not in parent:
            return False
        v = sink
        path = []
        while v != source:
            u = parent[v]
            path.append((u, v))
            v = u
        units = min(graph[u][v] for u, v in path)
        for u, v in path:
            graph[u][v] -= units
            graph[v][u] += units
        sent += units
    return True


def check(a, b, totals):
    m, n = len(a), len(b)
    parents = a + tuple(d << m for d in b)
    words = []
    for ranks in extensions(parents):
        cross = sum(1 << (i * n + j) for i in range(m) for j in range(n)
                    if ranks[i] < ranks[m + j])
        words.append((ranks, cross))
    totals[0] += 1
    totals[1] += len(words)
    for k in range(3, m + 1):
        for marked in combinations(range(m), k):
            table = defaultdict(Counter)
            for ranks, cross in words:
                table[tuple(ranks[v] for v in marked)][cross] += 1
            for i in range(k):
                sections = defaultdict(list)
                for r in table:
                    sections[r[:i] + r[i + 1:]].append(r)
                for section in sections.values():
                    section.sort()
                    for left, right in zip(section, section[1:]):
                        assert inclusion_flow(table[right], table[left]), (
                            a, b, marked, left, right
                        )
                        totals[2] += 1
                        totals[3] += right[i] > left[i] + 1
            for target in table:
                ordering = sorted(range(k), key=target.__getitem__)
                for later in table:
                    if target != later and all(u <= v for u, v in zip(target, later)):
                        state = list(later)
                        for i in ordering:
                            state[i] = target[i]
                            assert tuple(state) in table, (a, b, marked, target, later, tuple(state))
                        totals[4] += 1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=int, default=0,
                        help="additional seeded 5+2 examples; use 35 for the full check")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to enable the integer checks.")
    if args.samples < 0:
        parser.error("The number of samples must be nonnegative.")
    totals = [0] * 5
    for m in (3, 4):
        for n in range(1, 7 - m):
            for a in posets(m):
                for b in posets(n):
                    check(a, b, totals)
    print("(pairs, words, transports, non-neighbor transports, coordinate paths)", totals, flush=True)
    rng = Random(394751)
    for _ in range(args.samples):
        check(rng.choice(posets(5)), rng.choice(posets(2)), totals)
    if args.samples:
        print("with 5+2 samples", totals)
