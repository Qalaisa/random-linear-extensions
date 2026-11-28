"""Check the two-sided comparison formula directly on finite posets."""

from collections import defaultdict
from fractions import Fraction
from itertools import product


def cap(width):
    if width == 2:
        return (0, 0, 2), 0, Fraction(1, 3)
    if width == 3:
        return (0, 0, 1, 1, 7), 1, Fraction(3, 11)
    raise ValueError("The explicit six-partner examples have width 2 or 3")


def make_poset(left, right, width):
    needs, port, probability = cap(width)
    size = len(needs)
    dual = tuple(sum(1 << (size-1-j) for j in range(size) if needs[j] >> i & 1)
                 for i in reversed(range(size)))
    blocks = [(dual, size-1-port)]
    digits = (5,) + left[::-1] + (2,) + right + (5,)
    for digit in digits:
        chain = tuple(((1 << i) - 1) & ~1 for i in range(1, digit))
        blocks.append(((0,) + chain, 0))
    blocks.append((needs, port))
    pred = []
    previous_port = None
    for local, distinguished in blocks:
        n = len(pred)
        all_prior = (1 << n) - 1
        for j, mask in enumerate(local):
            earlier = all_prior
            if j == distinguished and previous_port is not None:
                earlier ^= 1 << previous_port
            pred.append(earlier | (mask << n))
        previous_port = n + distinguished
    center = size + 5 + sum(left)
    return pred, (center, center+1), probability


def count_all_pairs(pred):
    n = len(pred)
    succ = [0] * n
    for j, mask in enumerate(pred):
        for i in range(j):
            if mask >> i & 1:
                assert pred[i] & ~mask == 0
                succ[i] |= 1 << j
    allbits = (1 << n) - 1
    inc = [allbits ^ ((1 << i) | pred[i] | succ[i]) for i in range(n)]
    assert max(x.bit_count() for x in inc) <= 6
    starts = {0: 1}
    paths = []
    for rank in range(n):
        onward = defaultdict(int)
        layer = []
        for ideal, count in starts.items():
            for i, mask in enumerate(pred):
                bit = 1 << i
                if ideal & bit or mask & ~ideal:
                    continue
                nxt = ideal | bit
                onward[nxt] += count
                layer.append((ideal, nxt, i, count))
        paths.append(layer)
        starts = onward
    total = starts[allbits]
    backward = {allbits: 1}
    counts = defaultdict(int)
    for layer in reversed(paths):
        previous = defaultdict(int)
        for ideal, nxt, i, count in layer:
            previous[ideal] += backward[nxt]
            remaining = inc[i] & ~nxt
            while remaining:
                bit = remaining & -remaining
                j = bit.bit_length()-1
                counts[i, j] += count * backward[nxt]
                remaining ^= bit
        backward = previous
    assert backward[0] == total
    for (i, j), count in counts.items():
        assert count + counts[j, i] == total
    return {pair: Fraction(count, total) for pair, count in counts.items()}


def message(word, probability):
    tail = 1 / (5 + probability)
    for d in reversed(word):
        tail = 1 / (d + tail)
    return tail


def main():
    digits = (1, 3, 5)
    assert sum(Fraction(1, a*b+a+1) for a, b in product(digits, repeat=2)) == Fraction(1414241, 1263405)
    cases = winners = 0
    for width, prefix_size in product((2, 3), (0, 2, 3)):
        for a, b in product(product(digits, repeat=2), repeat=2):
            left, right = (3,) * prefix_size + a, (3,) * prefix_size + b
            pred, center, probability = make_poset(left, right, width)
            pairs = count_all_pairs(pred)
            l, r = message(left, probability), message(right, probability)
            central = (1+l)/(2+l+r)
            assert pairs[center] == central
            h = min(probability, Fraction(1, 6))
            others = max(min(v, 1-v) for (i,j), v in pairs.items()
                         if i < j and (i,j) != center)
            # For these two caps the odd-block bound is the largest bound.
            assert others <= Fraction(1,2) - h/14
            if prefix_size >= 2:
                assert min(central, 1-central) > others
                winners += 1
            cases += 1
    print(f"{cases} exact two-sided tests; {winners} shared-prefix cases with a unique maximizer.")


if __name__ == "__main__":
    main()
