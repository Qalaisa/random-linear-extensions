"""Verify sharp-threshold prefix covers by exact dynamic path costs."""

import json
from pathlib import Path
from collections import Counter
from itertools import product
import sys


def verify_file(path):
    cert=json.loads(path.read_text(encoding="utf-8"))
    N,D=cert["capNom"],cert["capDen"]
    branch,lag,depth=cert["branch"],cert["maxLag"],cert["limit"]
    specs={(139536949,400000000):{("w-positive",3,10),("w-zero",5,29)},
           (224681,644076):{("w-positive",3,10),("head",5,41),("tile",5,13)}}
    assert (branch,lag,depth) in specs[N,D]
    is_tile=branch=="tile"
    zero=branch in {"head","w-zero"}
    origin=(0,1,0) if is_tile else (0,0,0)
    head="1312031201320132100333002132"
    periodic="03120132"
    cut_lower=64728056468835
    cut_scale=10**14
    def word(trace):
        previous=origin
        digits=[]
        for state in trace:
            digits.append(str(2*(state[0]-previous[0])+state[1]-previous[1]))
            previous=state
        return "".join(digits)
    low=[(0,1,1),(1,2,1),(1,3,2),(2,3,2)]
    low.extend([(2,4,3)] if branch=="w-positive" else [(2,3,3),(3,4,3)])
    if is_tile:
        low=[]
    leaves={tuple(map(tuple,k)):dict(w) for k,w in cert["nodes"]}
    assert len(leaves)==len(cert["nodes"])
    removed=Counter()
    open_nodes=Counter()
    exits=[]

    def check(trace,weights):
        # At a new layer, cost[i] is the sum of previous costs of paths
        # ending here. The certificate charges the new rank at this vertex.
        # Sparse weights are applied immediately, rather than constructing
        # full path-feature matrices or replaying the numerical search.
        assert weights and all(type(i) is int and i>=0 and
                               type(w) is int and w>0 for i,w in weights.items())
        count,upper,cost={0:1},{0:1},{0:0}
        row=0
        if is_tile:
            count={0:100000,1:76690}
            upper={0:100000,1:76720}
            cost={0:cut_lower*weights.get(0,0)-N*100000*weights.get(1,0),
                  1:-cut_scale*weights.get(0,0)+(D-N)*76690*weights.get(1,0)}
            row=2
        for rank,(lo,hi,m) in enumerate(trace,1):
            interval=range(lo,hi+1)
            count={i:count.get(i-1,0)+count.get(i,0) for i in interval}
            upper={i:upper.get(i-1,0)+upper.get(i,0) for i in interval}
            cost={i:cost.get(i-1,0)+cost.get(i,0) for i in interval}
            assert min(count.values())>0
            def charge_event(sign, offset, base, bound):
                nonlocal row
                w=weights.get(row)
                if w:
                    for i in interval:
                        coeff=base*(sign*(i-m)>=offset)-bound
                        cost[i]+=w*coeff*(count[i] if coeff>=0 else upper[i])
                row+=1
            for sign,dist in [(-1,m-lo),(1,hi-m)]:
                if dist:
                    charge_event(sign,1,D,N)
            for sign,dist,edge in [(-1,m-lo,m==hi),(1,hi-m,m==lo)]:
                ratio_den=D if edge else D-N
                for k in range(2,min(dist,lag)+1):
                    div=D*ratio_den**(k-1)
                    ceil=(10000*N**k+div-1)//div
                    charge_event(sign,k,10000,ceil)
            if zero or is_tile:
                for sign,dist,edge in [(-1,m-lo,m==hi),(1,hi-m,m==lo)]:
                    S=D-(1 if edge else 2)*N
                    for k in range(1,dist+1):
                        y=m+k*sign
                        z=y-sign
                        w=weights.get(row,0)
                        cost[y]+=w*S*count[y]
                        cost[z]-=w*N*upper[z]
                        row+=1
                        if k>1:
                            w=weights.get(row,0)
                            cost[y]+=w*S*count[m+sign]
                            cost[z]-=w*N*upper[m]
                            row+=1
            if branch=="head" and rank==len(head) and word(trace[:rank])==head:
                assert hi==lo+1
                cost[lo]+=cut_lower*weights.get(row,0)
                cost[hi]-=cut_scale*weights.get(row,0)
                row+=1
        assert max(weights)<row and min(cost.values())>=0,(trace,cost)

    def visit(trace):
        k=len(trace)
        if trace in leaves:
            check(trace,leaves.pop(trace))
            removed[k]+=1
            return
        target=(head+periodic if branch=="head" else periodic if is_tile else "")
        if trace and target and k==len(target) and word(trace)==target:
            l,_,j=trace[-1]
            if j==l:
                exits.append(trace)
                return
        assert k<depth,("uncovered trace",trace)
        open_nodes[k]+=1
        lo,hi,m=trace[-1] if trace else origin
        for dx,dy,dz in product((0,1),repeat=3):
            state=lo+dx,hi+dy,m+dz
            l,r,j=state
            if not l<=j<=r:
                continue
            if k<len(low) and state!=low[k]:
                continue
            if k==5 and branch=="w-positive" and (l!=2 or j!=3):
                continue
            if zero and k==5 and j!=3:
                continue
            if not is_tile and k==6 and (j!=4 or zero and l!=3):
                continue
            visit(trace+(state,))

    visit(())
    assert not leaves
    assert len(exits)==int(branch in {"head","tile"})
    print(branch,"depth",depth,"valid leaves",sum(removed.values()))
    print("cuts",dict(sorted(removed.items())))
    print("endpoints covered",sum(open_nodes.values()))
    if exits:
        print("unique permitted exit",word(exits[0]))


if __name__=="__main__":
    root=Path(__file__).resolve().parent
    names=["sah_extremal_positive_10.json","sah_extremal_head_41.json","sah_extremal_tile_13.json"]
    if "--preliminary" in sys.argv:
        names=["sah_nine_w_positive_sharp_10.json","sah_nine_w_zero_29.json"]
    for name in names:
        verify_file(root/name)
