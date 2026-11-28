"""Rational corner checks for the eight-step periodic family."""

from fractions import Fraction as F
from itertools import product

H="1312031201320132100333002132"
Q="03120132"
R="0312"


def forward(word, start):
    layers=[(0,len(start)-1)]
    weights=[start]
    for letter in word:
        low,high=layers[-1]
        d=int(letter)
        a,b=low+d//2,high+d%2
        old=dict(zip(range(low,high+1),weights[-1]))
        weights.append([old.get(z-1,0)+old.get(z,0) for z in range(a,b+1)])
        layers.append((a,b))
    return layers,weights


def probabilities(word, front, terminal):
    layers,weights=forward(word,front)
    ans={}
    tail=terminal
    for k in range(len(word),-1,-1):
        low,high=layers[k]
        mass=[x*y for x,y in zip(weights[k],tail,strict=True)]
        total=sum(mass)
        prefix=0
        for i,atom in enumerate(mass[:-1]):
            prefix+=atom
            ans[k,i]=F(prefix,total)
        if k:
            values=dict(zip(range(low,high+1),tail))
            a,b=layers[k-1]
            tail=[values.get(z,0)+values.get(z+1,0) for z in range(a,b+1)]
    return ans


def bound_corners(word, frontiers, tails, cap, head=False):
    corners=[probabilities(word,u,v) for u,v in product(frontiers,tails)]
    worst=F(0)
    for key in corners[0]:
        vals=[c[key] for c in corners]
        assert all(v<F(1,2) for v in vals) or all(v>F(1,2) for v in vals)
        # The denominator is common to all comparisons at each fixed pair
        # of boundary vectors. The sign of a fixed tail minus cap is bilinear.
        minors=[min(v,1-v) for v in vals]
        if head and key==(1,0):
            assert min(minors)>F(34884,100000)
        else:
            worst=max(worst,max(minors))
            assert max(minors)<cap
    return worst


def main():
    left=F(725,1000),F(768,1000)
    right=F(644,1000),F(649,1000)
    near=F(6472,10000),F(6474,10000)
    center=F(536,1000),F(538,1000)
    def inside(x,box): return box[0]<=x<=box[1]
    def ratio_matrix(word):
        col0=forward(word,[1,0])[1][-1]
        col1=forward(word,[0,1])[1][-1]
        return list(map(list,zip(col0,col1)))
    assert ratio_matrix(R)==[[5,3],[4,3]]
    assert ratio_matrix(Q)==[[42,27],[32,21]]
    full=forward(H,[1])[1][-1]
    # Constrain the first move to B, then use the remaining 27 letters.
    first_b=forward(H[1:],[1,0])[1][-1]
    assert full==[1998180,1449492] and first_b==[697050,505644]
    assert inside(F(full[1],full[0]),left)
    for y in left:
        assert inside((32+21*y)/(42+27*y),left)
        yy=(4+3*y)/(5+3*y)
        assert inside(1/(1+yy),center)
    for c in center:
        assert inside((3+3*c)/(5+4*c),right)
    for x in right:
        assert inside((27+21*x)/(42+32*x),near)
    assert all(inside(x,right) for x in near)
    mid=bound_corners(Q,[[1,y] for y in left],[[1,x] for x in right],F(348,1000))
    last=bound_corners(R,[[1,y] for y in left],[[1,c] for c in center],F(345,1000))
    lead=bound_corners(H,[[1]],[[1,x] for x in near],F(34883,100000),head=True)
    print("upper bounds on other comparisons")
    print("period",mid,"last four letters",last,"head",lead)
    print("first comparison ratio (697050+505644*x)/(1998180+1449492*x)")


if __name__=="__main__":
    main()
