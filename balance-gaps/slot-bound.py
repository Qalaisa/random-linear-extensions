"""One adjacent exchange in the two-chain slot bound (integer arithmetic)."""

from itertools import combinations_with_replacement, product


# Number of elements, multiplicity at zero, positive multiplicities.
ENDS = {
    "0": (0, 1, (0,)), "1": (1, 1, (1,)), "C": (2, 1, (2,)),
    "A": (2, 2, (1,)), "E": (3, 3, (1, 2)),
}


def excess(w, m, k, l, mp, kp, lp):
    left, right = m + k * l, mp + kp * lp
    return ((6 * (w + 1) - 56) * left * right
            - 3 * k * l * (l + 1) * right - 3 * kp * lp * (lp + 1) * left)


def after_swap(shape, k, l):
    if l > 1:
        return [(k, l - 1)]
    if shape == "E":
        return [(0, 0), (3 - k, 1)]
    return [(0, 0)]


def bound(n, left, right):
    d, m, weights = ENDS[left]
    u, mp, weightsp = ENDS[right]
    w = n - 1 - d - u
    best = None
    for k, kp in product(weights, weightsp):
        for l in range(w if k else 1):
            for lp in range(min(w - 1, w - l) + 1 if kp else 1):
                score = excess(w, m, k, l, mp, kp, lp)
                if l + lp == w:
                    score += min(excess(w, m, t, i, mp, tp, j)
                                 for t, i in after_swap(left, k, l)
                                 for tp, j in after_swap(right, kp, lp))
                best = score if best is None else min(score, best)
    return best


if __name__ == "__main__":
    expected = {
        21: (38, ["CC", "CA", "CE", "AE", "EE"]),
        22: (28, ["CE", "EE"]),
        23: (58, []),
    }
    for n in expected:
        values = {p + q: bound(n, p, q)
                  for p, q in combinations_with_replacement(ENDS, 2)}
        result = min(x for x in values.values() if x > 0), [
            pair for pair, x in values.items() if x <= 0]
        assert result == expected[n]
        print(n, values)
