# SPDX-License-Identifier: MIT
"""Audit point counts and tilted quadrant inequalities from complete extension counts."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations
from random import Random

from order_words import extensions, natural_orders


def check_table(table, n, degree):
    active_k = sorted({k for k, _ in table})
    active_l = sorted({l for _, l in table})
    minors = quadrants = 0
    for i, j in combinations(active_k, 2):
        for a, b in combinations(active_l, 2):
            boundary = ((i == active_k[0] or j == active_k[-1])
                        and (a == active_l[0] or b == active_l[-1]))
            if (j-i >= degree and b-a >= degree) or boundary:
                assert table[i, a] * table[j, b] <= table[j, a] * table[i, b]
                minors += 1

    # Integer weights proportional to s^k t^l, for two opposite tilts.
    weights = [
        ([2**k for k in range(n)], [3**(n-k) for k in range(n)]),
        ([2**(n-k) for k in range(n)], [3**k for k in range(n)]),
    ]
    for u, v in weights:
        weighted = [(k, l, count * u[k] * v[l]) for (k, l), count in table.items()]
        total = sum(c for _, _, c in weighted)
        for i in active_k[1:]:
            row = sum(c for k, _, c in weighted if k >= i)
            for j in active_l[1:]:
                col = sum(c for _, l, c in weighted if l >= j)
                both = sum(c for k, l, c in weighted if k >= i and l >= j)
                assert total * both <= row * col
                quadrants += 1
    return minors, quadrants


def pivot_degree(pred, y):
    w = [i for i in range(len(pred)) if i != y
         and not (pred[i] >> y & 1 or pred[y] >> i & 1)]
    return max((sum(i != j and not (pred[i] >> j & 1 or pred[j] >> i & 1)
                    for j in w) for i in w), default=0)


def small(n):
    stats = Counter()
    for pred in natural_orders(n):
        triples = [(x, y, z) for x, y, z in combinations(range(n), 3)
                   if pred[y] >> x & 1 and pred[z] >> y & 1]
        if not triples:
            continue
        words = extensions(pred)
        for x, y, z in triples:
            table = Counter((r[y]-r[x], r[z]-r[y]) for r in words)
            degree = pivot_degree(pred, y)
            m, q = check_table(table, n, degree)
            stats.update(triples=1, matching=int(degree <= 1), minors=m, quadrants=q)
    return dict(stats)


def sampled(n, count, seed):
    rng = Random(seed)
    total = Counter()
    for trial in range(count):
        # Alternating unrestricted samples and samples built around two-point layers.
        x, y, z = 0, n//2, n-1
        pred = [0] * n
        if trial % 2 == 0:
            d = list(range(y-2))
            w = list(range(y-2, y)) + list(range(y+1, y+3))
            u = list(range(y+3, n))
            for i in d:
                for j in d:
                    if i < j and rng.randrange(3) == 0:
                        pred[j] |= 1 << i
                pred[y] |= 1 << i
                for j in w:
                    if rng.randrange(4) == 0:
                        pred[j] |= 1 << i
            for j in u:
                pred[j] |= 1 << y
                for i in w + u:
                    if i < j and rng.randrange(4) == 0:
                        pred[j] |= 1 << i
            for j in w[2:]:
                for i in w[:2]:
                    pred[j] |= 1 << i
        else:
            for j in range(n):
                for i in range(j):
                    if rng.randrange(5) == 0:
                        pred[j] |= 1 << i
        pred[y] |= 1 << x
        pred[z] |= 1 << y
        for j in range(n):
            for i in range(j):
                if pred[j] >> i & 1:
                    pred[j] |= pred[i]
        # Independent extension DP. Store at each prefix the two marked ranks
        # already seen. On appending z, complete the suffix by ordinary ideal DP.
        full = (1 << n)-1

        @cache
        def moves(mask):
            return [i for i in range(n) if not mask >> i & 1 and not pred[i] & ~mask]

        @cache
        def finish(mask):
            if mask == full:
                return 1
            return sum(finish(mask | 1 << i) for i in moves(mask))

        layer = {(0, 0, 0): 1}
        table = Counter()
        for rank in range(1, n+1):
            next_layer = Counter()
            for (mask, rx, ry), ways in layer.items():
                for i in moves(mask):
                    after = mask | 1 << i
                    if i == z:
                        table[ry-rx, rank-ry] += ways * finish(after)
                    else:
                        next_layer[after, rank if i == x else rx, rank if i == y else ry] += ways
            layer = next_layer
        assert sum(table.values()) == finish(0)
        degree = pivot_degree(pred, y)
        m, q = check_table(table, n, degree)
        total.update(triples=1, matching=int(degree <= 1), minors=m, quadrants=q)
    return dict(total)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--small", type=int, default=6,
                        help="size for exhaustive enumeration (default: 6)")
    parser.add_argument("--size", type=int, default=13,
                        help="size for sampled ideal-path counts (default: 13)")
    parser.add_argument("--trials", type=int, default=32,
                        help="number of seeded samples (default: 32)")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to enable the integer checks.")
    if args.small < 3 or args.size < 6 or args.trials < 0:
        parser.error("Use --small >= 3, --size >= 6, and --trials >= 0.")
    print("complete extensions", small(args.small))
    print("ideal paths", sampled(args.size, args.trials, 20261128))
