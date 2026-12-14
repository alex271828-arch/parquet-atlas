"""Cover the all-D fold with outward-rounded necessary shared rim tests."""
from functools import cache
from fractions import Fraction as F
from itertools import product
from flint import ctx
from parquet_c10_belts import D
from parquet_hp_window import boundary_transfer, quad_domain
from parquet_hp_outer import ball,spokes
from parquet_z_4444_continuous_cover import obligations
from parquet_z_4444_isolated_rim import rim_types

T,Z,R=(3,)*3,(3,3,6,6),(4,)*4
lo,hi=quad_domain(10,D)

@cache
def ends(t):
    x=lo+(hi-lo)*t.numerator/t.denominator
    return ball(x),ball(boundary_transfer(10,D,x))

def slab(a,b):
    x,y=[p.union(q) for p,q in zip(ends(a),ends(b))]
    h,r=spokes(10,D,x,y)
    return r,h,h,r

def groups():
    for p,a,b in product((T,Z),repeat=3):
        w=(a, b if b==T else (3,6,6,3))
        # Begin/end at rim corners of the two flanking rectangles; all
        # tested rim edges join vertices lying on these three chosen panels.
        rim=rim_types((p,R),w)
        yield ''.join('T' if u==T else 'Z' for u in (a,p,b)),[rim[-1],*rim[:-1]]

def test(i,n):
    local,fits,crown=obligations(slab(F(i,n),F(i+1,n)))
    out=[]
    for k,rim in groups():
        if not all(local(v)[2]!=() for v in rim):continue
        if not all(fits(l,r) for l,r in zip(rim,rim[1:])):continue
        if not all(crown(l,v,r) for l,v,r in zip(rim,rim[1:],rim[2:])):continue
        out.append(k)
    return tuple(out)


if __name__=='__main__':
    from collections import Counter
    from sys import argv
    n=int(argv[1]) if len(argv)>1 else 64
    with ctx.workprec(160):
        results=[test(i,n) for i in range(n)]
    for i,v in enumerate(results):
        if i==0 or v!=results[i-1]: print(i,v)
