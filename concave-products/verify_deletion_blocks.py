# SPDX-License-Identifier: MIT
"""Check the sharp equal-size deletion bound on all naturally labeled posets."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from math import factorial


def natural_orders(n):
    """Return the predecessor masks of each poset having 0,...,n-1 as an extension."""
    if n == 0:
        yield ()
        return
    for old in natural_orders(n - 1):
        # The predecessors of the new maximal label form an ideal.
        for ideal in range(1 << len(old)):
            if all(not (ideal >> j & 1) or not (below & ~ideal)
                   for j, below in enumerate(old)):
                yield old + (ideal,)


def extension_counts(pred):
    """Count extensions of every induced subposet by choosing its first label."""
    counts = [1] + [0] * ((1 << len(pred)) - 1)
    for mask in range(1, len(counts)):
        counts[mask] = sum(counts[mask ^ (1 << j)]
                           for j, below in enumerate(pred)
                           if mask >> j & 1 and not (below & mask))
    return counts


def check(pred, totals):
    n = len(pred)
    full = (1 << n) - 1
    above = [sum(1 << j for j in range(n) if pred[j] >> i & 1) for i in range(n)]
    lower_covers = [sum(1 << j for j in range(n)
                        if below >> j & 1 and not (above[j] & below)) for below in pred]
    counts = extension_counts(pred)
    for size in range(1, n // 2 + 1):
        d = n - 2 * size
        # With v(S) = e(S)/|S|!, the asserted bound is
        # v(P)v(Q)/(v(Q+A)v(Q+B)) >= (s+1)^2 (s!)^2/(2s+1)!.
        left_factor = counts[full] * factorial(d + size)**2 * factorial(2 * size + 1)
        right_factor = factorial(n) * factorial(d) * (size + 1)**2 * factorial(size)**2
        for labels in combinations(range(n), 2 * size):
            marked = sum(1 << i for i in labels)
            rest = full ^ marked
            # Place the smallest label in A to count each unordered pair once.
            for other in combinations(labels[1:], size - 1):
                first = (1 << labels[0]) | sum(1 << i for i in other)
                second = marked ^ first
                if any(lower_covers[i] & (second if first >> i & 1 else first)
                       for i in labels):
                    continue
                left = left_factor * counts[rest]
                right = right_factor * counts[rest | first] * counts[rest | second]
                incomparable = all(not ((pred[i] | above[i]) & second)
                                   for i in (labels[0], *other))
                if left < right or (incomparable and left == right):
                    raise AssertionError((pred, first, second, left, right))
                totals["admissible_pairs"] += 1
                totals["incomparable_pairs"] += incomparable
                totals["equalities"] += left == right


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--through", type=int, default=6,
                        help="largest number of elements to enumerate (default: 6)")
    args = parser.parse_args()
    if args.through < 2:
        parser.error("--through must be at least 2")
    grand = Counter()
    keys = ("posets", "admissible_pairs", "incomparable_pairs", "equalities")
    print("size", *keys)
    for n in range(2, args.through + 1):
        row = Counter()
        for poset in natural_orders(n):
            check(poset, row)
            row["posets"] += 1
        print(n, *(row[key] for key in keys), flush=True)
        grand.update(row)
    print("total", *(grand[key] for key in keys))
