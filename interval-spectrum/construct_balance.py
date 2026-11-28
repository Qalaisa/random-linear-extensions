"""Build a width-2 or width-3 poset near a requested balance constant."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from check_interval_spectrum import (CERTIFICATES, RIGHT, READOUT_FILE, READOUT_RIGHT,
                                    READOUT_TARGET, counts, readout_data, reconstruct, right_map)


def local_order(row):
    n, lo, hi, a, b = row.split()
    pred = reconstruct(int(n), lo, hi)
    order = []
    seen = 0
    while len(order) < len(pred):
        x = next(i for i, need in enumerate(pred) if not seen >> i & 1 and not need & ~seen)
        seen |= 1 << x
        order.append(x)
    old_to_new = {x:i for i,x in enumerate(order)}
    new = tuple(sum(1 << old_to_new[y] for y in order if pred[x] >> y & 1) for x in order)
    return new, old_to_new[int(a)], old_to_new[int(b)]


def construct(target, tolerance, width, degree, folder, size=None):
    low = F(103,212) if degree == 5 else F(99,224)
    if not low <= target <= F(1,2) or tolerance is not None and tolerance <= 0:
        raise ValueError("Choose a target in the certified interval and a positive tolerance.")
    left = ((0,0), None, 0)
    center = ((0,0), 0, 0)
    if degree == 5:
        interval, _, _ = CERTIFICATES[degree]
        domain = RIGHT
        filename = "interval_blocks_degree5.txt"
        residual = F(3,2)/target - F(5,2)
        leading = [left, center]
        cap = ((0, 0, 2), 0, None) if width == 2 else ((0, 0, 1, 1, 7), 0, None)
        cap_probability = F(1,3) if width == 2 else F(8,11)
        ending = [cap]
        response = lambda r: min(3/(5+2*r),1-3/(5+2*r))
    else:
        interval, domain, filename = READOUT_TARGET, READOUT_RIGHT, READOUT_FILE
        caprows = (folder / "interval_readouts_d6_4_9.txt").read_text().splitlines()
        caprow, residual, stats = choose_readout(caprows,target)
        leading = [local_order(caprow)]
        if width == 2:
            ending, cap_probability = [((0,0),0,None)], F(1,2)
        else:
            ending = [((0,0),0,1),((0,0,1,1,7),0,None)]
            cap_probability = F(19,30)
        response = lambda r: cap_balance(stats,r)
    raw = (folder / filename).read_text().splitlines()
    blocks = [local_order(line) for line in raw if line.strip()]
    data = [counts(*block) for block in blocks]
    images = [sorted(right_map(table, r) for r in interval) for table in data]
    word = []
    kappa = max(abs(F(e*z-u*v,1)/(e+v*domain[0])**2) for e,u,v,z in data)
    radius = domain[1]-domain[0]
    fixed_size = sum(len(block[0]) for block in leading+ending)
    if size is not None and size < fixed_size+12:
        raise ValueError(f"This size construction requires at least {fixed_size+12} elements.")
    steps = None if size is None else (size-fixed_size-12)//12
    while (len(word)<steps if steps is not None else radius>tolerance):
        i = next(j for j,(lo,hi) in enumerate(images) if lo <= residual <= hi)
        e,u,v,z = data[i]
        residual = (u-e*residual)/(v*residual-z)
        assert interval[0] <= residual <= interval[1]
        word.append(i)
        radius *= kappa
    if size is not None:
        remaining = size-fixed_size-sum(len(blocks[i][0]) for i in word)
        fives = remaining % 4
        fours = (remaining-5*fives)//4
        for count, block_size in ((fours,4),(fives,5)):
            index = next(i for i,block in enumerate(blocks) if len(block[0])==block_size)
            word.extend([index]*count)
    r = cap_probability
    for i in reversed(word):
        r = right_map(data[i],r)
    predicted = response(r)
    pred = []
    previous_exit = None
    for local, entrance, exit_port in leading+[blocks[i] for i in word]+ending:
        offset = len(pred)
        earlier = (1 << offset)-1
        for x,need in enumerate(local):
            mask = earlier | (need << offset)
            if x == entrance and previous_exit is not None:
                mask ^= 1 << previous_exit
            pred.append(mask)
        previous_exit = None if exit_port is None else offset+exit_port
    assert size is None or len(pred)==size
    return pred, word, predicted, radius


def cap_balance(stats, r):
    e,v,events = stats
    probabilities = ((c+d*r)/(e+v*r) for c,d in events)
    return max(min(p,1-p) for p in probabilities)


def choose_readout(rows, target):
    for row in rows:
        stats = readout_data(row.split())
        e,v,events = stats
        candidates = set(READOUT_TARGET)
        for c,d in events:
            for p in (target,1-target):
                if d != p*v:
                    candidates.add((p*e-c)/(d-p*v))
        for r in sorted(candidates):
            if READOUT_TARGET[0] <= r <= READOUT_TARGET[1] and cap_balance(stats,r)==target:
                return row, r, stats
    raise AssertionError("The readout intervals should cover the target.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("target", type=F, nargs="?", default=F(49,100))
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--error", type=F, help="Approximation tolerance (default 1/10^12).")
    mode.add_argument("--size", type=int, help="Construct on exactly this many elements.")
    p.add_argument("--width", type=int, choices=(2,3), default=3)
    p.add_argument("--degree", type=int, choices=(5,6), default=5)
    p.add_argument("--tables", type=Path, default=Path(__file__).with_name("inverse"))
    p.add_argument("--verify", action="store_true", help="Count all pairs from the actual output relation.")
    p.add_argument("--output", type=Path, help="Write predecessor bit masks as JSON, using zero-based labels.")
    args=p.parse_args()
    tolerance = args.error if args.error is not None else F(1,10**12)
    pred, word, predicted, bound = construct(args.target,tolerance,args.width,args.degree,args.tables,args.size)
    print("vertices",len(pred),"table rows (one-based)",[i+1 for i in word])
    print("encoded smaller-side probability",predicted)
    if args.size is not None:
        print("guaranteed error bound",float(bound))
    if args.verify:
        from check_full_spectrum import count_all_pairs
        pairs = count_all_pairs(pred)
        delta = max(min(p,1-p) for p in pairs.values())
        assert delta >= predicted and abs(delta-args.target) <= bound
        print("balance from all pairs",delta,"absolute error",float(abs(delta-args.target)))
    if args.output:
        import json
        args.output.write_text(json.dumps({"predecessor_masks":pred},indent=2),encoding="utf-8")


if __name__ == "__main__":
    main()
