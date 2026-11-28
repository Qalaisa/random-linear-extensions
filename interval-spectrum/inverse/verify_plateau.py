"""Exact finite certificates for the interval [99/224,1/2] at degree six."""
from fractions import Fraction as F
from pathlib import Path
from verify_interval import enumerate_code, verify_block

I=F(13,25),F(14,25)
LBOX=F(33,100),F(67,100)
RBOX=F(39,100),F(66,100)
THRESHOLD=F(99,224)
BASE=Path(__file__).parent

def readout(line):
    n,a,b,inc,orders=enumerate_code(line)
    e=len(orders);v=sum(t[b]==n-1 for t in orders)
    assert v and LBOX[0]<=F(v,e)<=LBOX[1]
    degree=max(sum(i==x or i==y for x,y in inc)+(i==b) for i in range(n))
    assert degree<=6
    endpoints=[]
    for r in I:
        weights=[r.denominator+r.numerator*(t[b]==n-1) for t in orders]
        den=sum(weights)
        signed=[2*sum(w for t,w in zip(orders,weights) if t[x]<t[y])-den for x,y in inc]
        balance=F(1,2)-min(F(abs(g),2*den) for g in signed)
        endpoints.append((balance,signed))
    (val1,s1),(val2,s2)=endpoints
    crossed=any(x*y<=0 for x,y in zip(s1,s2))
    return min(val1,val2),F(1,2) if crossed else max(val1,val2),len(inc)

def main():
    lines=(BASE/'interval_blocks_d6_box39_66_33_67.txt').read_text().splitlines()
    data=[verify_block(line,I,LBOX,RBOX) for line in lines]
    assert max(r[3] for r in data)<=6
    assert min(r[2] for r in data)>=F(1,2)-THRESHOLD
    pt=I[0]; overlap=[]
    for l,r,*rest in data:
        assert l<=pt<r
        overlap.append(pt-l);pt=r
    assert pt>=I[1]
    print('coding blocks',len(data),'internal pairs',sum(r[5] for r in data))
    print('internal gap',min(r[2] for r in data),'contraction',max(r[4] for r in data))
    print('degree',max(r[3] for r in data),'cover overlap',min(overlap),'cover end',pt)
    lines=(BASE/'interval_readouts_d6_4_9.txt').read_text().splitlines()
    pt=F(1,2)
    for l,r,m in map(readout,lines):
        assert l<pt<=r
        print('readout range',l,r)
        pt=l
    assert pt<=THRESHOLD
    # Width-two closing cap: a marked two-point antichain.
    assert RBOX[0]<=F(1,2)<=RBOX[1] and 1/(2+LBOX[0])<=THRESHOLD
    # Width-three cap: a distinct-port two-point antichain followed by W.
    h=F(8,11)
    assert RBOX[0]<=(1+h)/(2+h)<=RBOX[1]
    assert 1/(1+(1+LBOX[0])*(1+h))<=THRESHOLD
    cap_left=(1+LBOX[1])/(2+LBOX[1])
    assert cap_left*h/(1+cap_left*h)<=THRESHOLD
    # In W a minority event has <=4 extensions, and at most 4 start at port 1.
    # The signed margin in the tilted count is at least 3 for all 0 <= tilt <= 1.
    assert F(1,2)-F(3,2*(11+8))<=THRESHOLD
    assert max(LBOX)*max(RBOX)/(1+max(LBOX)*max(RBOX))<=THRESHOLD
    print('simultaneous interval',THRESHOLD,F(1,2),'readouts',len(lines))
    
if __name__=='__main__':main()
