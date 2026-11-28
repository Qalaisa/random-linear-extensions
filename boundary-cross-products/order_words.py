# SPDX-License-Identifier: MIT
"""Enumerate naturally labeled posets and linear extensions."""


def natural_orders(n, pred=()):
    """Yield predecessor masks for each order consistent with 0, ..., n-1."""
    if len(pred) == n:
        yield pred
        return
    for mask in range(1 << len(pred)):
        if all(not (parents & ~mask) for i, parents in enumerate(pred) if mask & (1 << i)):
            yield from natural_orders(n, pred + (mask,))


def extensions(pred):
    """Return one tuple of one-based positions per linear extension."""
    full = (1 << len(pred)) - 1
    ranks = [0] * len(pred)

    def visit(used):
        if used == full:
            yield tuple(ranks)
            return
        for label, parents in enumerate(pred):
            bit = 1 << label
            if (used & bit) == 0 and (parents & ~used) == 0:
                ranks[label] = used.bit_count() + 1
                yield from visit(used | bit)

    return list(visit(0))
