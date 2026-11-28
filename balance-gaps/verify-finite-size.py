"""Check exact constants, the dual-word overlap and the two finite family rows."""

from fractions import Fraction as F
from itertools import product

from sah_corridor_mirror_verify import verify
from sah_periodic_mirror_verify import H, Q


def longest_cyclic_overlap(left, right):
    length = len(left)
    assert len(right) == length
    longest = 0
    for a, b in product(range(length), repeat=2):
        for offset in range(length):
            if left[(a + offset) % length] != right[(b + offset) % length]:
                longest = max(longest, offset)
                break
        else:
            raise ValueError("the periods agree up to rotation")
    return longest


def verify_radical():
    # Check n(z) = R*d(z) coefficientwise over Q[sqrt(433)].
    z_a, z_b = F(-21, 64), F(3, 64)
    r_a, r_b = F(10999528681, 31531330288), F(-3105, 31531330288)
    d_a, d_b = 1998180 + 1449492*z_a, 1449492*z_b
    assert (697050 + 505644*z_a, 505644*z_b) == (
        r_a*d_a + 433*r_b*d_b, r_a*d_b + r_b*d_a)
    cutoff = F(224681, 644076)
    seed = F(64728056468835, 10**14)
    value = (697050+505644*seed)/(1998180+1449492*seed)
    assert 32*seed*seed+21*seed-27 < 0
    assert value < cutoff < F(348843, 1000000)
    # The 41-point value is below Sah's proposed beta by rational squaring.
    threshold = F(15348247, 43997656)*16812976-5864893
    assert threshold < 0 or threshold**2 < 27**2*57


if __name__ == "__main__":
    verify_radical()
    dual = Q[::-1].translate(str.maketrans("12", "21"))
    swapped = dual.translate(str.maketrans("03", "30"))
    assert (dual, swapped) == ("13201230", "10231203")
    assert [longest_cyclic_overlap(Q, word) for word in (dual, swapped)] == [5, 4]
    cases = [(1, 2200472369054668800, F(13162174248109, 37731007699840)),
             (2, 8654273223970738164480, F(106513841785271, 305335160346024))]
    for m, expected_total, expected_delta in cases:
        total, _, witnesses = verify(H + Q*m + "0312", "0", expected_delta)
        assert total == expected_total
        assert witnesses == [(1, 1), (33+8*m, 32+8*m)]
    print("Quadratic identity, cutoffs, dual overlaps and finite family rows verified.")
