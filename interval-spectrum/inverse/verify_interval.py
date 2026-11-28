"""Verify an interval in the balance spectrum by exact integer comparisons."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import sys

I = F(12,25), F(17,25)
RBOX = F(3,10), F(3,4)
LBOX = F(1,5), F(4,5)

def enumerate_code(line):
    ns,ls,hs,astr,bstr=line.split()
    n,a,b=map(int,(ns,astr,bstr))
    lo=list(map(int,ls));hi=list(map(int,hs))
    p=len(lo);q=n-p
    assert len(hi)==p and lo==sorted(lo) and hi==sorted(hi)
    assert all(0<=l<h<=q for l,h in zip(lo,hi))
    assert lo[0]==0 and hi[-1]==q and all(lo[i]<hi[i-1] for i in range(1,p))
    assert 0<=a<n and 0<=b<n
    inc=[(i,p+j) for i in range(p) for j in range(lo[i],hi[i])]
    relations=[(i,p+j) if j>=hi[i] else (p+j,i) for i in range(p) for j in range(q)
               if (i,p+j) not in inc]
    orders=[]
    for a_positions in combinations(range(n),p):
        rank=a_positions+tuple(x for x in range(n) if x not in a_positions)
        if all(rank[x]<rank[y] for x,y in relations):
            orders.append(rank)
    return n,a,b,inc,orders

def verify_block(line, target=I, lbox=LBOX, rbox=RBOX):
    n,a,b,inc,orders=enumerate_code(line)
    e=len(orders)
    u=sum(t[a]==0 for t in orders)
    v=sum(t[b]==n-1 for t in orders)
    z=sum(t[a]==0 and t[b]==n-1 for t in orders)
    assert u and v and e>1
    def f(r): return (u+z*r)/(e+v*r)
    def g(l): return (v+z*l)/(e+u*l)
    assert all(rbox[0]<=f(r)<=rbox[1] for r in rbox)
    assert all(lbox[0]<=g(l)<=lbox[1] for l in lbox)
    lipschitz=abs(z*e-u*v)/(e+v*rbox[0])**2
    assert lipschitz<1
    margin=F(1,2)
    signs={pair:[] for pair in inc}
    for l,r in product(lbox,rbox):
        weight=[(l.denominator+l.numerator*(rank[a]==0))*
                (r.denominator+r.numerator*(rank[b]==n-1)) for rank in orders]
        den=sum(weight)
        for x,y in inc:
            amp=2*sum(w for rank,w in zip(orders,weight) if rank[x]<rank[y])-den
            assert abs(amp)*500>=den
            margin=min(margin,F(abs(amp),2*den))
            signs[x,y].append(amp)
    assert all(min(vals)>0 or max(vals)<0 for vals in signs.values())
    degree=max(sum(x==i or y==i for x,y in inc)+(i==a)+(i==b) for i in range(n))
    return (min(map(f,target)),max(map(f,target)),margin,degree,lipschitz,len(inc))

def main():
    choices={5: (F(1,2),F(16,25)), 6: (F(1,2),F(63,100))}
    d=int(sys.argv[1]) if len(sys.argv)>1 else 7
    target=choices.get(d,I)
    filename='interval_blocks.txt' if d==7 else f'interval_blocks_degree{d}.txt'
    lines=Path(__file__).with_name(filename).read_text(encoding='ascii').splitlines()
    data=[verify_block(line,target) for line in lines if line.strip()]
    assert all(x[3]<=d for x in data)
    right=target[0]; slack=[]
    for left,end,*_ in data:
        slack.append(right-left)
        assert left<=right<end
        right=end
    assert right>=target[1]
    print(f'{len(data)} blocks, {sum(a[-1] for a in data)} internal incomparable pairs')
    print('minimum internal distance from one half:',min(a[2] for a in data))
    print('maximum incomparability degree including seams:',max(a[3] for a in data))
    print('maximum contraction:',max(a[4] for a in data))
    print('minimum horizontal overlap:',min(slack),'final endpoint:',right)

if __name__=='__main__': main()
