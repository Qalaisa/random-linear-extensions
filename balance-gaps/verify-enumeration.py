"""Cross-check exact minima and the reported witnesses without the two-chain DP."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import re


def naturally_labeled(order, pred=(), ideals=(0,)):
    if len(pred) == order:
        yield pred, ideals
        return
    bit = 1 << len(pred)
    for downset in ideals:
        added = tuple(ideal | bit for ideal in ideals if ideal & downset == downset)
        yield from naturally_labeled(order, pred + (downset,), ideals + added)


def is_instance(pred, ideals):
    order = len(pred)
    cut_counts = [0] * (order + 1)
    for ideal in ideals:
        cut_counts[ideal.bit_count()] += 1
    if 1 in cut_counts[1:-1]:
        return False

    common = (1 << order) - 1
    has_triple = False
    for i, j, k in combinations(range(order), 3):
        if pred[j] & (1 << i) or pred[k] & ((1 << i) | (1 << j)):
            continue
        has_triple = True
        common &= (1 << i) | (1 << j) | (1 << k)
        if common == 0:
            return False
    return has_triple


def count_by_ideals(pred, ideals):
    order = len(pred)
    full = (1 << order) - 1
    layers = sorted(ideals)
    next_edges = {
        ideal: tuple((i, ideal | (1 << i)) for i, downset in enumerate(pred)
                     if downset & ideal == downset and not ideal & (1 << i))
        for ideal in layers
    }

    forward = dict.fromkeys(layers, 0)
    forward[0] = 1
    for ideal in layers:
        for _, larger in next_edges[ideal]:
            forward[larger] += forward[ideal]

    backward = {full: 1}
    for ideal in reversed(layers[:-1]):
        backward[ideal] = sum(backward[larger] for _, larger in next_edges[ideal])
    assert backward[0] == forward[full]

    counts = [[0] * order for _ in range(order)]
    for ideal, successors in next_edges.items():
        for j, larger in successors:
            uses_edge = forward[ideal] * backward[larger]
            for i in range(order):
                if ideal & (1 << i):
                    counts[i][j] += uses_edge
    total = forward[full]
    for i, j in combinations(range(order), 2):
        assert counts[i][j] + counts[j][i] == total
    return total, max(min(counts[i][j], counts[j][i])
                      for i, j in combinations(range(order), 2))


def brute_force(order):
    best = Fraction(1, 2)
    checked = 0
    for pred, ideals in naturally_labeled(order):
        if is_instance(pred, ideals):
            checked += 1
            total, minor = count_by_ideals(pred, ideals)
            best = min(best, Fraction(minor, total))
    return best, checked


def decode(order, a, lower, upper, d_a, d_b, t_a, t_b):
    b = order - 1 - a
    relations = [set() for _ in range(order)]
    for first, length in ((0, a), (a, b)):
        for i in range(first, first + length):
            relations[i].update(range(first, i))

    soonest_a = {count: r - count for r, count in enumerate(upper[1:], 1)
                 if count > upper[r - 1]}
    latest_a = {count: r - count for r, count in enumerate(lower[1:], 1)
                if count > lower[r - 1]}
    for i in range(a):
        relations[i].update(range(a, a + soonest_a[i + 1]))
        for j in range(latest_a[i + 1], b):
            relations[a + j].add(i)

    x = order - 1
    relations[x].update(range(d_a))
    relations[x].update(range(a, a + d_b))
    for successor in list(range(t_a, a)) + list(range(a + t_b, a + b)):
        relations[successor].add(x)
    for i, prior in enumerate(relations):
        assert i not in prior
        assert all(relations[j] <= prior for j in prior)

    linear = []
    while len(linear) < order:
        chosen = min(i for i in range(order) if i not in linear and relations[i] <= set(linear))
        linear.append(chosen)
    pred = tuple(sum(1 << linear.index(j) for j in relations[i]) for i in linear)
    ideals = tuple(mask for mask in range(1 << order)
                   if all(not mask & (1 << i) or downset & mask == downset
                          for i, downset in enumerate(pred)))
    assert is_instance(pred, ideals)
    return pred, ideals


BEST_LINE = re.compile(
    r"best=(\d+)/(\d+), reps=\d+; A=(\d+), L=\[([\d,]+)\], U=\[([\d,]+)\], "
    r"D=\((\d+),(\d+)\), T=\((\d+),(\d+)\), e=(\d+)"
)


def witnesses(log_path):
    seen = {}
    for line in log_path.read_text(encoding="utf-8-sig").splitlines():
        if line.startswith("N="):
            order = int(line.partition(" ")[0][2:])
        elif (match := BEST_LINE.search(line)) is not None:
            num, den, a, lower, upper, d_a, d_b, t_a, t_b, total = match.groups()
            pred, ideals = decode(order, int(a), list(map(int, lower.split(","))),
                                  list(map(int, upper.split(","))),
                                  int(d_a), int(d_b), int(t_a), int(t_b))
            counted_total, minor = count_by_ideals(pred, ideals)
            assert counted_total == int(total)
            seen[order] = Fraction(int(num), int(den))
            assert Fraction(minor, counted_total) == seen[order]
            print(f"Witness N={order}: e={counted_total}, delta={seen[order]}")
    return seen


def boundary_census(order, minimum_end_sum=0, max_antichain_ends=0, endpoint_bound=None):
    """Count covers and legal placements by boundary DP and Burnside."""
    m = order - 1
    if m < 7:
        raise ValueError("This census takes orders of at least eight.")
    rigid = endpoint_bound is None
    if rigid:
        shapes = ((2, 0), (2, 1), (1, 2), (0, 2))
        if max_antichain_ends:
            shapes += ((1, 1),)
    else:
        shapes = tuple((i, n - i) for n in range(endpoint_bound + 1) for i in range(n + 1))
    covers = placements = 0
    for a in range(1, m // 2 + 1):
        b = m - a
        symmetries = ("identity", "dual", "swap", "both") if a == b else ("identity", "dual")

        def allows_role(count_a, count_b, lower, upper):
            if count_a == count_b == 1:
                return lower == 1 or upper == 1
            return lower == 1 if count_a == 2 else upper == 1

        def accepts(r, l, u, ends):
            if rigid:
                if r == 1 and (l, u) != (0, 1):
                    return False
                if r == m - 1 and (l, u) != (a - 1, a):
                    return False
                if r == 2 and l != 1 and u != 1:
                    return False
                if r == m - 2 and a - u != 1 and a - l != 1:
                    return False
            if ends is None:
                return True
            da, db, ua, ub = ends
            d, t = da + db, m - ua - ub
            ta, tb = a - ua, b - ub
            if rigid and (r == 2 and not allows_role(da, db, l, u)
                          or r == m - 2 and not allows_role(ua, ub, a - u, a - l)):
                return False
            if l == u and 0 < r < m and (r <= d or r >= t):
                return False
            if (r == d and not l <= da <= u) or (r == t and not l <= ta <= u):
                return False
            if da and ub and r == da + tb and l < da:
                return False
            if db and ua and r == db + ta and u > ta:
                return False
            return True

        def count(ends, symmetry, chains_only=False):
            reverse = symmetry in ("dual", "both")
            last = m // 2 if reverse else m
            front = Counter({(0, 0): 1})
            for r in range(1, last + 1):
                following = Counter()
                for (lo, hi), ways in front.items():
                    for l in range(max(lo, r - b), min(lo + 1, a) + 1):
                        for u in range(max(hi, l), min(hi + 1, a) + 1):
                            if chains_only and l != u:
                                continue
                            if not accepts(r, l, u, ends):
                                continue
                            if symmetry == "swap" and l + u != r:
                                continue
                            if symmetry == "dual" and not accepts(m - r, a - u, a - l, ends):
                                continue
                            if symmetry == "both" and not accepts(m - r, a - r + l, a - r + u, ends):
                                continue
                            following[l, u] += ways
                front = following
            if symmetry == "dual" and m % 2 == 1:
                return sum(ways for (l, u), ways in front.items() if a - l - u in (0, 1))
            if symmetry == "dual":
                return sum(ways for (l, u), ways in front.items() if a == l + u)
            if symmetry == "both":
                return sum(front.values())
            return front[a, a]

        # Q and Q^* have equally many admissible placements. For a self-dual
        # boundary corridor all its placements remain in the reported census.
        def nonchains(ends, symmetry):
            total = count(ends, symmetry)
            return total if rigid else total - count(ends, symmetry, chains_only=True)

        cover_sum = sum(nonchains(None, symmetry) for symmetry in symmetries)
        assert cover_sum % len(symmetries) == 0
        covers += cover_sum // len(symmetries)
        total = 0
        for da, db in shapes:
            for ua, ub in shapes:
                if da + ua >= a or db + ub >= b:
                    continue
                if da + db + ua + ub < minimum_end_sum:
                    continue
                if rigid and int(da == db == 1) + int(ua == ub == 1) > max_antichain_ends:
                    continue
                ends = da, db, ua, ub
                total += sum(nonchains(ends, symmetry) for symmetry in symmetries)
        assert total % len(symmetries) == 0
        placements += total // len(symmetries)
    mode = "Rigid boundary census" if rigid else "Boundary census"
    print(f"{mode} N={order}: corridors={covers}, placements={placements}")
    return covers, placements


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--brute-order", type=int, default=7)
    parser.add_argument("--census-order", "--rigid-order", type=int)
    parser.add_argument("--census-log", "--rigid-log", type=Path)
    parser.add_argument("--census-minimum-end-sum", type=int, default=0)
    parser.add_argument("--census-max-antichain-ends", type=int, default=0)
    parser.add_argument("--census-endpoint-bound", type=int)
    parser.add_argument("logs", nargs="*", type=Path)
    args = parser.parse_args()
    expected = {}
    for log_path in args.logs:
        expected.update(witnesses(log_path))
    for order in range(3, args.brute_order + 1):
        observed, checked = brute_force(order)
        if order in expected:
            assert observed == expected[order]
        print(f"Naturally labeled N={order}: checked={checked}, min={observed}")
    if args.census_order is not None:
        covers, placements = boundary_census(
            args.census_order, args.census_minimum_end_sum, args.census_max_antichain_ends,
            args.census_endpoint_bound)
        if args.census_log is not None:
            pattern = rf"^N={args.census_order} corridors=(\d+) placements=(\d+) "
            matches = re.findall(pattern, args.census_log.read_text(encoding="utf-8-sig"), re.M)
            assert matches and all((int(c), int(p)) == (covers, placements) for c, p in matches)


if __name__ == "__main__":
    main()
