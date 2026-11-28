"""Reconstruct the certificate posets and audit the interval by exact subset counts."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

LEFT = F(1, 5), F(4, 5)
RIGHT = F(3, 10), F(3, 4)
CERTIFICATES = {
    5: ((F(1, 2), F(16, 25)), F(3, 212), 125),
}
READOUT_LEFT = F(33,100), F(67,100)
READOUT_RIGHT = F(39,100), F(66,100)
READOUT_TARGET = F(13,25), F(14,25)
READOUT_FILE = "interval_blocks_d6_box39_66_33_67.txt"


def reconstruct(n, lows, highs):
    p = len(lows)
    q = n-p
    pairs = {(i, j) for i in range(n) for j in range(i+1, n)
             if (i < p) == (j < p)}
    for a in range(p):
        for b in range(q):
            if b < int(lows[a]):
                pairs.add((p+b, a))
            if b >= int(highs[a]):
                pairs.add((a, p+b))
    pred = [sum(1 << x for x in range(n) if (x,y) in pairs) for y in range(n)]
    assert all(not pred[x] >> x & 1 and not (pred[x] & ~pred[y]) for x,y in pairs)
    return tuple(pred)


def counts(pred, a, b, order=None):
    n = len(pred)
    whole = (1 << n)-1
    need = list(pred)
    if order is not None:
        earlier, later = order
        need[later] |= 1 << earlier

    @lru_cache(None)
    def ways(mask, force_first, force_last):
        if mask == whole:
            return 1
        total = 0
        for x in range(n):
            bit = 1 << x
            if mask & bit or need[x] & ~mask:
                continue
            if force_first and not mask and x != a:
                continue
            if force_last and x == b and mask | bit != whole:
                continue
            total += ways(mask | bit, force_first, force_last)
        return total

    return tuple(ways(0, first, last) for last, first in product((False, True), repeat=2))


def right_map(table, r):
    e, u, v, z = table
    return (u+z*r)/(e+v*r)


def left_map(table, l):
    e, u, v, z = table
    return (v+z*l)/(e+u*l)


def weight(table, l, r):
    e, u, v, z = table
    return e+u*l+v*r+z*l*r


def check_block(fields, target, margin, left_box=LEFT, right_box=RIGHT):
    n, lows, highs, a, b = fields
    n, a, b = int(n), int(a), int(b)
    pred = reconstruct(n, lows, highs)
    assert not pred[a] and all(not m >> b & 1 for m in pred)
    inc = [{j for j in range(n) if i != j and not (pred[j] >> i & 1 or pred[i] >> j & 1)}
           for i in range(n)]
    connected = {0}
    while True:
        enlarged = connected.union(*(inc[i] for i in connected))
        if enlarged == connected:
            break
        connected = enlarged
    assert len(connected) == n
    degree = max(len(others)+(i==a)+(i==b) for i,others in enumerate(inc))
    table = counts(pred, a, b)
    e, u, v, z = table
    assert e*z != u*v
    assert max(abs(F(e*z-u*v,1)/(e+v*t)**2) for t in right_box) < 1
    assert all(right_box[0] <= right_map(table, r) <= right_box[1] for r in right_box)
    assert all(left_box[0] <= left_map(table, l) <= left_box[1] for l in left_box)
    strength = F(1,2)
    for x, incomparable in enumerate(inc):
        for y in incomparable:
            if x >= y:
                continue
            event = counts(pred, a, b, (x, y))
            biases = [weight(event,l,r)/weight(table,l,r)-F(1,2)
                      for l,r in product(left_box,right_box)]
            assert all(v >= margin for v in biases) or all(v <= -margin for v in biases)
            strength = min(strength, *(abs(v) for v in biases))
    image = sorted(right_map(table,r) for r in target)
    return table, degree, strength, image


def readout_data(fields):
    n, lows, highs, a, b = fields
    n, a, b = int(n), int(a), int(b)
    pred = reconstruct(n,lows,highs)
    assert all(not m >> b & 1 for m in pred)
    e, _, v, _ = counts(pred,a,b)
    assert READOUT_LEFT[0] <= F(v,e) <= READOUT_LEFT[1]
    events = []
    graph = [set() for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if not (pred[i] >> j & 1 or pred[j] >> i & 1):
                graph[i].add(j)
                graph[j].add(i)
                c, _, d, _ = counts(pred,a,b,(i,j))
                events.append((c,d))
    assert max(len(neigh)+(i==b) for i,neigh in enumerate(graph)) <= 6
    seen = {b}
    for _ in range(n):
        seen |= set.union(*(graph[i] for i in seen))
    assert len(seen)==n
    return e, v, events


def readout_range(data):
    e,v,events = data
    at_ends = [F(0),F(0)]
    crosses = False
    for c,d in events:
        pa,pb = [(c+d*r)/(e+v*r) for r in READOUT_TARGET]
        crosses |= (2*pa-1)*(2*pb-1) <= 0
        for i,p in enumerate((pa,pb)):
            at_ends[i] = max(at_ends[i],min(p,1-p))
    return min(at_ends), F(1,2) if crosses else max(at_ends)


def covered_right(start, intervals):
    for lo, hi in sorted(intervals):
        if lo <= start:
            start = max(start,hi)
    return start


def main():
    folder = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("inverse")
    for degree, (target, margin, expected_size) in CERTIFICATES.items():
        filename = folder / f"interval_blocks_degree{degree}.txt"
        rows = [line.split() for line in filename.read_text().splitlines() if line.strip()]
        verified = [check_block(row, target, margin) for row in rows]
        furthest = covered_right(target[0], (item[3] for item in verified))
        assert furthest >= target[1] and len(rows) == expected_size
        assert max(item[1] for item in verified) == degree
        assert min(item[2] for item in verified) == margin
        print(len(rows), "blocks; degree", degree, "; minimum bias", margin, "; interval", target)
    desired_low = F(99,224)
    rows = (folder / READOUT_FILE).read_text().splitlines()
    verified = [check_block(row.split(),READOUT_TARGET,F(1,2)-desired_low,READOUT_LEFT,READOUT_RIGHT)
                for row in rows]
    assert covered_right(READOUT_TARGET[0],(item[3] for item in verified)) >= READOUT_TARGET[1]
    assert len(rows)==134 and max(item[1] for item in verified)==6
    print("coding blocks",len(rows),"minimum bias",min(item[2] for item in verified))
    sizes = sorted({int(row.split()[0]) for row in rows})
    print("available block sizes",sizes)
    ranges = [readout_range(readout_data(row.split())) for row in
              (folder / "interval_readouts_d6_4_9.txt").read_text().splitlines()]
    print("readout ranges",[(str(lo),str(hi)) for lo,hi in ranges])
    assert len(ranges)==9 and covered_right(desired_low,ranges) >= F(1,2)


if __name__ == "__main__":
    main()
