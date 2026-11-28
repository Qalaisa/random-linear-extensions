"""Independent prefix-cover check, using path counts back from each leaf column."""

import json
from fractions import Fraction
from itertools import product
from pathlib import Path


def children(trace, branch):
    fixed = [(0, 1, 1), (1, 2, 1), (1, 3, 2), (2, 3, 2)]
    fixed.append((2, 4, 3) if branch == "w-positive" else (2, 3, 3))
    if branch == "w-zero":
        fixed.append((3, 4, 3))
    k = len(trace) + 1
    l, u, m = trace[-1] if trace else (0, 0, 0)
    for state in product(range(l, l + 2), range(u, u + 2), range(m, m + 2)):
        a, b, c = state
        if not a <= c <= b or (k <= len(fixed) and state != fixed[k - 1]):
            continue
        if k == 6 and branch == "w-positive" and (a, c) != (2, 3):
            continue
        if k == 7 and (c != 4 or (branch == "w-zero" and a != 3)):
            continue
        yield state


def exact_rows(state, prefix, cap, lag, adjacent):
    lo, hi, m = state
    n, d = cap.numerator, cap.denominator
    indices = range(lo, hi + 1)
    for sign, available in ((-1, m - lo), (1, hi - m)):
        if available:
            yield [prefix[x] * (d * (sign * (x - m) >= 1) - n) for x in indices]
    for sign, available, edge in ((-1, m - lo, m == hi), (1, hi - m, m == lo)):
        ratio = cap if edge else cap / (1 - cap)
        for k in range(2, min(available, lag) + 1):
            upper = 10000 * cap * ratio ** (k - 1)
            rounded = -(-upper.numerator // upper.denominator)
            yield [prefix[x] * (10000 * (sign * (x - m) >= k) - rounded)
                   for x in indices]
    if adjacent:
        for sign, available, edge in ((-1, m - lo, m == hi), (1, hi - m, m == lo)):
            mass = d - (n if edge else 2 * n)
            for k in range(1, available + 1):
                x, y = m + sign * k, m + sign * (k - 1)
                yield [mass * prefix[x] if j == x else
                       -n * prefix[y] if j == y else 0 for j in indices]
                if k >= 2:
                    yield [mass * prefix[m + sign] if j == x else
                           -n * prefix[m] if j == y else 0 for j in indices]


def verify_leaf(trace, weights, cap, lag, adjacent):
    # Aggregate row charges once for each rank. A separate backward count
    # below evaluates the contribution of each rank to each terminal column.
    prefix = {0: 1}
    row_index = 0
    charges = []
    for state in trace:
        lo, hi, _ = state
        prefix = {i: prefix.get(i - 1, 0) + prefix.get(i, 0) for i in range(lo, hi + 1)}
        charge = [0] * len(prefix)
        for row in exact_rows(state, prefix, cap, lag, adjacent):
            if row_index in weights:
                weight = weights[row_index]
                charge = [a + weight * b for a, b in zip(charge, row)]
            row_index += 1
        charges.append(charge)
    assert weights and max(weights) < row_index
    lo, hi, _ = trace[-1]
    for target in range(lo, hi + 1):
        paths_to_target = {target: 1}
        total = 0
        for state, charge in zip(reversed(trace), reversed(charges)):
            low, high, _ = state
            paths_to_target = {i: paths_to_target.get(i, 0) for i in range(low, high + 1)}
            total += sum(charge[i - low] * paths_to_target.get(i, 0)
                         for i in range(low, high + 1))
            paths_to_target = {
                i: paths_to_target.get(i, 0) + paths_to_target.get(i + 1, 0)
                for i in range(low - 1, high + 1)
            }
        assert total >= 0, (trace, target, total)


def verify(path, branch, lag, depth):
    data = json.loads(path.read_text(encoding="utf-8"))
    assert (data["branch"], data["maxLag"], data["limit"]) == (branch, lag, depth)
    cap = Fraction(data["capNom"], data["capDen"])
    assert cap == Fraction(139536949, 400000000)
    leaves = set()
    edges = {}
    for states, pairs in data["nodes"]:
        trace = tuple(tuple(s) for s in states)
        assert trace and len(trace) <= depth and trace not in leaves
        leaves.add(trace)
        for i, state in enumerate(trace):
            edges.setdefault(trace[:i], set()).add(state)
        weights = dict(pairs)
        assert len(weights) == len(pairs)
        assert all(type(k) is int and k >= 0 and type(v) is int and v > 0
                   for k, v in pairs)
        verify_leaf(trace, weights, cap, lag, branch == "w-zero")
    assert leaves.isdisjoint(edges)
    for parent, outgoing in edges.items():
        assert outgoing == set(children(parent, branch)), parent
    print(branch, len(leaves), "leaves and", len(edges), "complete branch sets")


if __name__ == "__main__":
    source = Path(__file__).resolve().parent
    verify(source / "sah_nine_w_positive_sharp_10.json", "w-positive", 3, 10)
    verify(source / "sah_nine_w_zero_29.json", "w-zero", 5, 29)
