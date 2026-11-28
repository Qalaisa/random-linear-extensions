#!/usr/bin/env python3
"""Verify the 57-point counterexample to Sah's Conjecture 5.1.

Run with --pairs to print the two extension counts for every unordered pair.
The exact value of beta is from Theorem 1.5 in arXiv:1811.01500v2.
"""

import argparse
from fractions import Fraction
from functools import cache
from itertools import combinations


W = "1312031201320132031201320312"
SWAP = str.maketrans("12", "21")
WORD = W + "0" + W[::-1].translate(SWAP)
PAPER_UPPER = (1, 2, 3, 4, 6, 6, 8, 8, 9, 10, 12, 12, 13, 14, 16,
               16, 18, 18, 20, 20, 22, 22, 24, 24, 26, 26, 28, 28, 28)


def boundary_orders(word):
    """Decode each digit as 2 * delta_lower + delta_upper."""
    orders = []
    for shift in (1, 0):
        order = []
        counts = {"A": 0, "B": 0}
        for digit in word:
            chain = "A" if (int(digit) >> shift) & 1 else "B"
            counts[chain] += 1
            order.append(f"{chain}{counts[chain]}")
        orders.append(order)
    return orders


def extension_count(predecessors):
    """Count topological orders by taking any currently available element."""
    full = (1 << len(predecessors)) - 1

    @cache
    def count(ideal):
        if ideal == full:
            return 1
        remaining = full ^ ideal
        total = 0
        while remaining:
            bit = remaining & -remaining
            remaining ^= bit
            if not predecessors[bit.bit_length() - 1] & ~ideal:
                total += count(ideal | bit)
        return total

    return count(0)


def constrained_count(predecessors, first, second):
    restricted = predecessors.copy()
    restricted[second] |= 1 << first
    return extension_count(restricted)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pairs", action="store_true")
    args = parser.parse_args()

    lower, upper = boundary_orders(WORD)
    assert set(lower) == set(upper)
    lower_a = upper_a = 0
    for low, high in zip(lower, upper):
        lower_a += low.startswith("A")
        upper_a += high.startswith("A")
        assert lower_a <= upper_a
    assert lower_a == upper_a == 29 and len(lower) == 57
    for order, expected in ((lower, PAPER_UPPER),
                            (upper, tuple(28 - x for x in reversed(PAPER_UPPER)))):
        b_before = 0
        observed = []
        for name in order:
            if name.startswith("B"):
                b_before += 1
            else:
                observed.append(b_before)
        assert tuple(observed) == expected
    names = [f"A{i}" for i in range(1, lower_a + 1)]
    names += [f"B{i}" for i in range(1, len(lower) - lower_a + 1)]

    ranks = [{name: i for i, name in enumerate(order)} for order in (lower, upper)]
    # The strict partial order is the intersection of two total orders.
    # Each contains the same two chains, so their intersection has width <= 2.
    predecessors = [
        sum(1 << i for i, other in enumerate(names)
            if all(rank[other] < rank[name] for rank in ranks))
        for name in names
    ]
    total = extension_count(predecessors)
    assert total > 0
    graph = [set() for _ in names]
    peak = 0
    maximizers = []
    incomparable_pairs = 0
    if args.pairs:
        print("x,y,extensions_with_x_before_y,extensions_with_y_before_x")
    for i, j in combinations(range(len(names)), 2):
        left = constrained_count(predecessors, i, j)
        right = constrained_count(predecessors, j, i)
        assert left + right == total
        incomparable = not (predecessors[i] & (1 << j) or predecessors[j] & (1 << i))
        assert incomparable == (left > 0 and right > 0)
        if incomparable:
            graph[i].add(j)
            graph[j].add(i)
            incomparable_pairs += 1
        if args.pairs:
            print(f"{names[i]},{names[j]},{left},{right}")
        minority = min(left, right)
        if minority > peak:
            peak = minority
            maximizers = []
        if minority == peak:
            maximizers.append((names[i], names[j], left, right))

    # Any nontrivial ordinal sum has a disconnected incomparability graph.
    reached = {0}
    pending = [0]
    while pending:
        new_vertices = graph[pending.pop()] - reached
        reached.update(new_vertices)
        pending.extend(new_vertices)
    assert len(reached) == len(names) and incomparable_pairs > 0

    # Compare peak / total with (5864893 + 27 * sqrt(57)) / 16812976.
    difference = 16812976 * peak - 5864893 * total
    radical_squared = 57 * (27 * total) ** 2
    square_margin = radical_squared - difference ** 2
    assert difference > 0 and square_margin > 0

    print(f"word: {WORD}")
    print(f"lower: {''.join(name[0] for name in lower)}")
    print(f"upper: {''.join(name[0] for name in upper)}")
    print(f"chain sizes: {lower_a}, {len(lower) - lower_a}")
    print(f"pair checks: {len(names) * (len(names) - 1) // 2}")
    print(f"incomparability graph: {len(reached)} vertices reached, {incomparable_pairs} edges")
    print(f"extensions: {total}")
    print(f"largest minority count: {peak}")
    print(f"balance constant: {Fraction(peak, total)}")
    print(f"maximizers (x, y, x first, y first): {maximizers}")
    print(f"positive side before squaring: {difference}")
    print(f"positive margin after squaring: {square_margin}")


if __name__ == "__main__":
    main()
