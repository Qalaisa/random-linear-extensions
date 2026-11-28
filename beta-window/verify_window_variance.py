"""Check the sharp window inequality and its equality condition by exact enumeration."""

import argparse
from collections import Counter


def natural_orders(n):
    """Add the next (largest named) point above an arbitrary old order ideal."""
    if not n:
        yield ()
        return
    for old in natural_orders(n - 1):
        for ideal in range(1 << len(old)):
            if all(not (ideal >> j & 1) or not (below & ~ideal)
                   for j, below in enumerate(old)):
                yield old + (ideal,)


def verify(below):
    n = len(below)
    above = [sum(1 << j for j in range(n) if below[j] >> i & 1) for i in range(n)]
    position = [0] * n
    rank_sum = [0] * n
    square_sum = [0] * n
    window_sum = [0] * n
    lower = [[j for j in range(n) if mask >> j & 1] for mask in below]
    upper = [[j for j in range(n) if mask >> j & 1] for mask in above]
    extension_count = 0

    def traverse(taken, rank):
        nonlocal extension_count
        if rank <= n:
            for i in range(n):
                if not (taken >> i & 1) and not (below[i] & ~taken):
                    position[i] = rank
                    traverse(taken | (1 << i), rank + 1)
            return
        extension_count += 1
        for i, r in enumerate(position):
            left = max((position[j] for j in lower[i]), default=0)
            right = min((position[j] for j in upper[i]), default=n + 1)
            rank_sum[i] += r
            square_sum[i] += r * r
            window_sum[i] += right - left

    traverse(0, 1)
    e = extension_count
    equal = 0
    for i in range(n):
        h, w = rank_sum[i], window_sum[i]
        lhs = (2 * (n + 1) * e + w) * (e * square_sum[i] - h * h)
        rhs = (w - 2 * e) * h * ((n + 1) * e - h)
        core = below[i] | above[i] | (1 << i)
        split = all(core >> j & 1 or not ((below[j] | above[j]) & core)
                    for j in range(n))
        if lhs > rhs or (lhs == rhs) != split:
            raise AssertionError((below, i, lhs, rhs, split))
        equal += int(lhs == rhs)
    return equal


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--through", type=int, default=6)
    args = parser.parse_args()
    for n in range(1, args.through + 1):
        counts = Counter()
        for below in natural_orders(n):
            counts["orders"] += 1
            counts["equal"] += verify(below)
        print(f"n={n} orders={counts['orders']} marked={n * counts['orders']} "
              f"equal={counts['equal']}", flush=True)


if __name__ == "__main__":
    main()
