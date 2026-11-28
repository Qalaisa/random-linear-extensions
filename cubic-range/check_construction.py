"""Count the extensions and rank distributions of the two-chain example."""

import argparse
from fractions import Fraction
from math import sqrt


def ceiling_floor(n, j):
    """The least integer at or above H(j) = j(n-j)/(4n)."""
    return (j * (n - j) + 4 * n - 1) // (4 * n)


def rank_counts(allowed):
    """Count paths through each A- and B-step, grouped by label and rank."""
    m = len(allowed) - 1
    forward = [[0] * (m + 1) for _ in range(m + 1)]
    backward = [[0] * (m + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        for j in range(m + 1):
            if allowed[i][j]:
                forward[i][j] = (
                    (i == j == 0)
                    + (forward[i - 1][j] if i else 0)
                    + (forward[i][j - 1] if j else 0)
                )
    for i in range(m, -1, -1):
        for j in range(m, -1, -1):
            if allowed[i][j]:
                backward[i][j] = (
                    (i == j == m)
                    + (backward[i + 1][j] if i < m else 0)
                    + (backward[i][j + 1] if j < m else 0)
                )
    total = forward[m][m]
    counts = [[0] * (2 * m + 1) for _ in range(2 * m)]
    for i in range(m + 1):
        for j in range(m + 1):
            completions = backward[i][j]
            if i:
                counts[i - 1][i + j] = forward[i - 1][j] * completions
            if j:
                counts[m + j - 1][i + j] = forward[i][j - 1] * completions
    assert total == backward[0][0] > 0
    assert all(sum(row) == total for row in counts)
    return total, counts


def check(n):
    if n < 64 or n % 64:
        raise ValueError("n must be a positive multiple of 64")
    m, a = n // 2, n // 4
    required = [0] * (m + 1)
    for u in range(m + 1):
        i = u + (u * (m - u) + 4 * n - 1) // (4 * n)
        j = 2 * u - i + 1
        if 1 <= i <= m and 1 <= j <= m:
            required[j] = max(required[j], i)
    for j in range(1, m + 1):
        required[j] = max(required[j], required[j - 1])

    # Build one state space from the order relations, the other from the floor.
    ideal_states = [[i >= required[j] for j in range(m + 1)] for i in range(m + 1)]
    def above_floor(i, j):
        if (i + j) % 2:
            return True
        u = (i + j) // 2
        return i - u + ceiling_floor(n, a) >= ceiling_floor(n, a + u)

    floor_states = [[above_floor(i, j) for j in range(m + 1)] for i in range(m + 1)]
    total, rows = rank_counts(ideal_states)
    assert (total, rows) == rank_counts(floor_states)

    degrees = [sum(r < i for r in required[1:]) for i in range(1, m + 1)]
    degrees.extend(m - r for r in required[1:])
    largest_variance = Fraction(0)
    for label, row in enumerate(rows):
        support = [rank for rank, count in enumerate(row) if count]
        assert support[-1] - support[0] == degrees[label]
        if label == m - 1:
            assert support[0] == m and support[-1] >= n - 2
        first = sum(rank * row[rank] for rank in support)
        second = sum(rank * rank * row[rank] for rank in support)
        largest_variance = max(largest_variance, Fraction(total * second - first**2, total**2))
    assert max(degrees) == m - 2
    print(f"n={n}  D={max(degrees)}  max_rank_sd={sqrt(largest_variance):.6f}  extensions={total}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", type=int, nargs="*", default=[64, 128, 256])
    for size in parser.parse_args().sizes:
        check(size)
