"""Closed-interval obstruction for the three degree-five belts with a fixed roof."""
from collections import Counter
from fractions import Fraction

from flint import arb,ctx

from parquet_k_five_rim import fixed_side, graph


def cover(k):
    x=fixed_side(k)
    pending=[(-1,1,0)]
    reasons=Counter()
    lengths=Fraction(0)
    depth=0
    while pending:
        a,b,n=pending.pop()
        y=(arb(a)/2**n).union(arb(b)/2**n)
        if graph(k,x,y):
            assert n<40,(k,a,b,n)
            pending.extend(((2*a,a+b,n+1),(a+b,2*b,n+1)))
            continue
        reasons[n]+=1
        lengths+=Fraction(b-a,2**n)
        depth=max(depth,n)
    assert lengths==2
    return {'roof':k,'interval':['-1','1'],'terminal_boxes_by_depth':dict(sorted(reasons.items())),'maximum_depth':depth}


if __name__=='__main__':
    import json
    with ctx.workprec(160):
        print(json.dumps([cover(k) for k in (1,2,3)],indent=2))
