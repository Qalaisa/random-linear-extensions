# SPDX-License-Identifier: MIT
"""Independent exact checks for the marked-rank simplex and its vertices."""

from fractions import Fraction
from functools import cache
from math import comb
from random import Random


@cache
def basis(d, u, N):
    A = [comb(j + d, d) for j in range(N + 1)]
    B = [comb(N - j + u, u) for j in range(N + 1)]
    q = [Fraction(a, b) for a, b in zip(A, B)]
    return A, B, q


def decompose(f, d, u, N):
    A, B, q = basis(d, u, N)
    if d + u == 0:
        assert len(set(f)) == 1
        return
    values = [Fraction(fi, bi) for fi, bi in zip(f, B)]
    slopes = [values[0] / q[0]]
    for j in range(1, N + 1):
        slopes.append((values[j] - values[j - 1]) / (q[j] - q[j - 1]))
    slopes.append(0)
    coeff = [(slopes[s] - slopes[s + 1]) / B[s] for s in range(N + 1)]
    assert min(coeff) >= 0
    for j in range(N + 1):
        assert sum(c * A[min(j, s)] * B[max(j, s)] for s, c in enumerate(coeff)) == f[j]


def count_ranks(pred, x):
    full = (1 << len(pred)) - 1

    @cache
    def suffix(I):
        if I == full:
            return 1
        return sum(suffix(I | 1 << t) for t, p in enumerate(pred)
                   if not I >> t & 1 and not p & ~I)

    forward = {0: 1}
    f = [0] * len(pred)
    for mask in range(full + 1):
        if mask not in forward:
            continue
        for t, p in enumerate(pred):
            if mask >> t & 1 or p & ~mask:
                continue
            new = mask | 1 << t
            if t == x:
                f[mask.bit_count()] += forward[mask] * suffix(new)
            else:
                forward[new] = forward.get(new, 0) + forward[mask]
    d = pred[x].bit_count()
    u = sum(p >> x & 1 for p in pred)
    N = len(pred) - 1 - d - u
    assert sum(f) == suffix(0)
    return f[d:d + N + 1], d, u, N


def check_extremizers(pred, x, f, d, u, N):
    if not d + u:
        return
    old = set(range(len(pred))) - {x}
    D = {i for i in old if pred[x] >> i & 1}
    U = {i for i in old if pred[i] >> x & 1}
    both = old - D - U

    def below(i, j):
        return bool(pred[j] >> i & 1)

    if D:
        L = {i for i in both if all(not below(a, i) for a in D)}
    else:
        L = {i for i in both if any(below(i, b) for b in U)}
    R = both - L
    split = (all(below(i, j) for i in L for j in R)
             and all(not below(a, i) for a in D for i in L)
             and all(below(a, j) for a in D for j in R)
             and all(below(i, b) for i in L for b in U)
             and all(not below(j, b) for j in R for b in U))
    A, B, _ = basis(d, u, N)
    for s in range(N + 1):
        peak = [A[min(j, s)] * B[max(j, s)] for j in range(N + 1)]
        proportional = all(fi * peak[0] == f[0] * pi for fi, pi in zip(f, peak))
        assert proportional == (split and s == len(L))


def check():
    n_caps = 0
    for d in range(5):
        for u in range(5):
            for N in range(9):
                A, B, _ = basis(d, u, N)
                for a in range(N + 1):
                    for r in range(N + 1):
                        decompose([A[min(j, a)] * B[max(j, r)] for j in range(N + 1)], d, u, N)
                        n_caps += 1
    random = Random(913105)
    n_posets = 0
    for n in range(2, 14):
        for _ in range(80):
            pred = [0] * n
            density = random.random() * .6
            for j in range(n):
                for i in range(j):
                    if random.random() < density:
                        pred[j] |= pred[i] | 1 << i
            x = random.randrange(n)
            f, d, u, N = count_ranks(pred, x)
            decompose(f, d, u, N)
            check_extremizers(pred, x, f, d, u, N)
            n_posets += 1
    print(n_caps, 'capped profiles and', n_posets, 'marked posets passed')


if __name__ == '__main__':
    check()
