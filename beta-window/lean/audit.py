"""Independent Python audit of the discrete bound and equality condition."""
def subsets(xs):
    if not xs:
        return [()]
    s = subsets(xs[1:])
    return s + [(xs[0],) + t for t in s]

def orders(n):
    if not n:
        yield ()
        return
    for p in orders(n - 1):
        for s in subsets(tuple(range(n - 1))):
            if all(set(p[x]).issubset(s) for x in s):
                yield p + (s,)

def extensions(p, pre=()):
    if len(pre) == len(p):
        yield pre
        return
    for x in range(len(p)):
        if x not in pre and set(p[x]).issubset(pre):
            yield from extensions(p, pre + (x,))

def check(p):
    n = len(p)
    N = n + 1
    es = list(extensions(p))
    e = len(es)
    assert e
    ranks = [{x: r for r, x in enumerate(ext, 1)} for ext in es]
    equal = 0
    for x in range(n):
        suc = [y for y in range(n) if x in p[y]]
        H = sum(r[x] for r in ranks)
        Q = sum(r[x] ** 2 for r in ranks)
        W = sum(min((r[y] for y in suc), default=N)
                - max((r[y] for y in p[x]), default=0) for r in ranks)
        core = {x, *p[x], *suc}
        split = all(not (y in p[z] or z in p[y])
                    for y in core for z in range(n) if z not in core)
        lhs = (2 * N * e + W) * (e * Q - H ** 2)
        rhs = (W - 2 * e) * H * (N * e - H)
        assert lhs <= rhs and ((lhs == rhs) == split), (p, x, lhs, rhs, split)
        equal += lhs == rhs
    return equal

if __name__ == '__main__':
    for n in range(1, 7):
        cnt = eq = 0
        for p in orders(n):
            cnt += 1
            eq += check(p)
        print(f'n={n} posets={cnt} marked={n*cnt} equality={eq}', flush=True)
