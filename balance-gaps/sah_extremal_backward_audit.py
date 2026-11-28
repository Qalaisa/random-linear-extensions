"""Audit the three periodic forcing covers independently of the forward verifier.

For the periodic cover, test each actual boundary vector at the two endpoints
of its allowed interval. Every terminal-column certificate is affine in that
vector. Source rows are those of the independent 29-layer backward checker.
"""

import json
from fractions import Fraction
from functools import lru_cache
from itertools import product
from pathlib import Path

from sah_frontier_backward_audit import exact_rows


CAP = Fraction(224681, 644076)
HEAD = "1312031201320132100333002132"
TILE = "03120132"
CUT = (64728056468835, -10**14)
ENDS = (76690, 76720)


def word(trace, root):
    return "".join(str(2 * (cur[0] - prev[0]) + cur[1] - prev[1])
                   for prev, cur in zip((root,) + trace, trace))


def children(trace, branch, root):
    if branch != "tile":
        fixed = [(0, 1, 1), (1, 2, 1), (1, 3, 2), (2, 3, 2)]
        fixed += [(2, 4, 3)] if branch == "w-positive" else [(2, 3, 3), (3, 4, 3)]
    else:
        fixed = []
    prev = trace[-1] if trace else root
    rank = len(trace) + 1
    for lo, hi, med in product(*(range(v, v + 2) for v in prev)):
        state = lo, hi, med
        if not lo <= med <= hi or (rank <= len(fixed) and state != fixed[rank - 1]):
            continue
        if branch == "w-positive" and rank == 6 and (lo != 2 or med != 3):
            continue
        if branch != "tile" and rank == 7 and (med != 4 or (branch == "head" and lo != 3)):
            continue
        yield state


def verify(path, branch, lag, depth):
    data = json.loads(path.read_text(encoding="utf8"))
    assert (data["branch"], data["maxLag"], data["limit"]) == (branch, lag, depth)
    assert Fraction(data["capNom"], data["capDen"]) == CAP
    tile = branch == "tile"
    root = (0, 1, 0) if tile else (0, 0, 0)
    permitted_word = {"head": HEAD + TILE, "tile": TILE, "w-positive": None}[branch]
    leaves, edges = set(), {}
    columns = 0

    @lru_cache(None)
    def rank_data(trace, boundary):
        if not trace:
            rows = ([CUT, (-CAP.numerator * 100000, (CAP.denominator - CAP.numerator) * boundary)]
                    if tile else [])
            return ((100000, boundary) if tile else (1,)), 0, rows
        parent_counts, parent_start, parent_rows = rank_data(trace[:-1], boundary)
        state = trace[-1]
        lo, hi, med = state
        parent_left = (trace[-2] if len(trace) > 1 else root)[0]
        old = dict(enumerate(parent_counts, parent_left))
        count = {i: old.get(i, 0) + old.get(i - 1, 0) for i in range(lo, hi + 1)}
        assert min(count.values()) > 0
        rows = list(exact_rows(state, count, CAP, lag, branch != "w-positive"))
        if branch == "head" and len(trace) == len(HEAD) and word(trace, root) == HEAD:
            assert hi == lo + 1
            rows.append(CUT)
        return tuple(count.values()), parent_start + len(parent_rows), rows

    for raw, cert in data["nodes"]:
        trace = tuple(map(tuple, raw))
        assert 1 <= len(trace) <= depth and trace not in leaves
        leaves.add(trace)
        for j, v in enumerate(trace):
            edges.setdefault(trace[:j], set()).add(v)
        weights = dict(cert)
        assert len(weights) == len(cert) and weights
        assert all(type(k) is int and k >= 0 and type(w) is int and w > 0 for k, w in cert)
        lo, hi, _ = trace[-1]
        for boundary in ENDS if tile else (0,):
            layers = []
            for j in range(len(trace) + 1):
                counts, start, rows = rank_data(trace[:j], boundary)
                local = [0] * len(counts)
                for k, w in cert:
                    if start <= k < start + len(rows):
                        row = rows[k - start]
                        local = [a + w * b for a, b in zip(local, row, strict=True)]
                layers.append((trace[j - 1] if j else root, local))
            assert max(weights) < start + len(rows)
            for target in range(lo, hi + 1):
                suffix = {target: 1}
                coefficient = 0
                for (left, right, _), local in reversed(layers):
                    suffix = {i: suffix.get(i, 0) for i in range(left, right + 1)}
                    coefficient += sum(a * suffix.get(i, 0) for i, a in enumerate(local, left))
                    suffix = {i: suffix.get(i, 0) + suffix.get(i + 1, 0)
                              for i in range(left - 1, right + 1)}
                assert coefficient >= 0, (branch, trace, target, boundary, coefficient)
                columns += 1
    assert leaves.isdisjoint(edges)
    gaps = []
    for trace, actual in edges.items():
        allowed = set(children(trace, branch, root))
        assert actual <= allowed
        gaps.extend(trace + (state,) for state in allowed - actual)
    assert len(gaps) == (permitted_word is not None)
    for trace in gaps:
        assert word(trace, root) == permitted_word and trace[-1][2] == trace[-1][0]
        assert all(a < b for a, b, _ in trace)
    print(branch, "leaves", len(leaves), "branch sets", len(edges), "terminal columns",
          columns, "exits", [word(t, root) for t in gaps])


def verify_boundaries():
    def decode(code, initial):
        values = initial
        for c in code:
            lower_move, upper_move = divmod(int(c), 2)
            shifted = (0,) + values + (0,)
            values = tuple(shifted[i] + shifted[i + 1]
                           for i in range(lower_move, len(values) + upper_move))
        return values
    head = decode(HEAD, (1,))
    first_b = decode(HEAD[1:], (1, 0))
    assert head == (1998180, 1449492) and first_b == (697050, 505644)
    m0, m1 = decode(TILE, (1, 0)), decode(TILE, (0, 1))
    assert m0 == (42, 32) and m1 == (27, 21)
    z0 = Fraction(CUT[0], -CUT[1])
    poly = lambda x: 32*x*x + 21*x - 27
    assert 0 < z0 and poly(z0) < 0
    g = lambda x: (first_b[0] + first_b[1]*x) / (head[0] + head[1]*x)
    assert first_b[1]*head[0] - first_b[0]*head[1] == -670680
    assert g(z0) < CAP
    a, b = (Fraction(end, 100000) for end in ENDS)
    forward = lambda y: (32 + 21*y) / (42 + 27*y)
    assert a < forward(Fraction(head[1], head[0])) < b
    assert a < forward(a) < forward(b) < b
    assert m0[0]*m1[1] - m0[1]*m1[0] == 18
    print("initial and repeated ratio checks passed")


def verify_case_nine_constants():
    f = Fraction
    b = f(348843, 10**6)
    assert CAP < b
    qmin, qmax = (1-b)/5, b/2
    tmin, hmax, dmin = (6-16*b)/5, (7*b-2)/5, (1-2*b)/3
    cut = f(71, 500)
    assert qmin < cut < qmax
    assert all(2*q + 3*(b-q)**2/(1-2*b) < f(71, 100) for q in (cut, qmax))
    assert 1 - f(71, 100)*(1-tmin) > b
    assert hmax**2/tmin < dmin
    assert 16*(b-f(1, 3)) < 1-2*b
    assert (78*b-24)/5 < 1-b and (196-532*b)/25 > b
    qtop = (13*b-4)/4
    assert 2*(1-b-2*qtop)/3-qtop > hmax
    assert 19*b/27 < 1-2*b and 1-8*b/5 > b and b < f(52, 149)
    assert 15-42*b > 0 and 9*hmax*hmax/qmin < 1-b
    assert 0 < (43*b-15)/9 < (2-5*b)/3-2*b/9
    assert 43*b-15 < 1-2*b
    print("case-nine reduction inequalities passed at 348843/1000000")


if __name__ == "__main__":
    source = Path(__file__).resolve().parent
    verify_case_nine_constants()
    verify_boundaries()
    for file, branch, lag, depth in [("positive_10", "w-positive", 3, 10),
                                     ("head_41", "head", 5, 41),
                                     ("tile_13", "tile", 5, 13)]:
        verify(source / ("sah_extremal_" + file + ".json"), branch, lag, depth)
