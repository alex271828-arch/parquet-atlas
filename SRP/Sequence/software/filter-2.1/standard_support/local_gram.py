"""Branch-safe necessary local Gram constraints for star-realizable fragments.

No coordinates, convex folds, or realization choice. A nonempty interval cover
means UNKNOWN. Empty cover is a proof of nonrealizability in Euclidean 3-space.
All arithmetic is outward rounded. No parent convex cover may be supplied.
"""
from itertools import combinations
from functools import lru_cache
from math import isqrt
from time import perf_counter

S=1<<52
FULL=(-S,S)
ONE=(S,S)
ZERO=(0,0)
class Impossible(Exception):pass

def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[1],-x[0])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
    q=(x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1])
    return min(q)//S,-(-max(q)//S)
def scale(x,n):return (x[0]*n,x[1]*n) if n>=0 else (x[1]*n,x[0]*n)
def div_int(x,n):return x[0]//n,-(-x[1]//n)
def square(x):
    lo=0 if x[0]<=0<=x[1] else min(x[0]*x[0],x[1]*x[1])
    hi=max(x[0]*x[0],x[1]*x[1])
    return lo//S,-(-hi//S)
def sqrt(x):
    if x[1]<0:raise Impossible
    lo=isqrt(max(0,x[0])*S);hi=isqrt(x[1]*S)
    return lo,hi+(hi*hi<x[1]*S)
def meet(x,y):
    r=(max(x[0],y[0]),min(x[1],y[1]))
    if r[0]>r[1]:raise Impossible
    return r
R2=sqrt((2*S,2*S));R5=sqrt((5*S,5*S))
SIDE={3:(S//2,S//2),4:ZERO,5:div_int(sub(ONE,R5),4),
      6:(-S//2,-S//2),8:neg(div_int(R2,2)),10:neg(div_int(add(ONE,R5),4))}

# Preserve the exact old constants and extend only the missing face sizes.
from .angle_intervals import side as rigorous_side

@lru_cache(maxsize=128)
def cosine(n):
    return SIDE[n] if n in SIDE else rigorous_side(n, S)

@lru_cache(maxsize=128)
def trig(n):
    c = cosine(n)
    return c, sqrt(sub(ONE, square(c)))

def det3(a,b,c):
    return sub(add(ONE,scale(mul(mul(a,b),c),2)),add(add(square(a),square(b)),square(c)))

@lru_cache(maxsize=32768)
def det4(a,b,c,d,e,f):
    # Off-diagonal entries 01,02,03,12,13,23; diagonal entries all one.
    result=ONE
    for x in (a,b,c,d,e,f):result=sub(result,square(x))
    for x,y,z in ((a,b,d),(a,c,e),(b,c,f),(d,e,f)):
        result=add(result,scale(mul(mul(x,y),z),2))
    for x,y in ((a,f),(b,e),(c,d)):result=add(result,mul(square(x),square(y)))
    for x,y,z,t in ((a,b,e,f),(a,c,d,f),(b,c,d,e)):
        result=sub(result,scale(mul(mul(x,y),mul(z,t)),2))
    return result


@lru_cache(maxsize=65536)
def contract3(a,b,c):
    """The original ordered three-variable contraction, memoized exactly.

    The caller uses this only for distinct DSU roots; aliased variables still
    follow the original dictionary updates. Cached values are immutable.
    """
    if det3(a,b,c)[1]<0:
        return None,'negative_3x3_Gram_minor'
    values=[a,b,c]
    try:
        for i,j,k in ((0,1,2),(1,0,2),(2,0,1)):
            x,y=values[j],values[k]
            radius=sqrt(mul(meet(sub(ONE,square(x)),(0,S)),meet(sub(ONE,square(y)),(0,S))))
            centre=mul(x,y)
            values[i]=meet(values[i],(centre[0]-radius[1],centre[1]+radius[1]))
    except Impossible:
        return None,'inconsistent_Gram_bounds'
    return tuple(values),None


def check(info, *, max_rounds=None, seconds=None):
    """Return excluded/reason/counters; timeout always retains UNKNOWN.

    Edges have length one. At vertex v, each local variable is a dot product
    between two unit incident edge rays. Across a two-faced edge vu, the dot
    product of the two neighboring rays agrees at v and u, independently of
    convexity. Disjoint-set union represents these equalities exactly.
    With no explicit round cap, intersect until the integer interval domains
    reach a fixed point. Their endpoints move monotonically on a finite grid.
    """
    start=perf_counter();deadline=None if seconds is None else start+seconds
    checks=0;rounds=0
    def finish(excluded,reason):
        limited = not excluded and reason in ('time_limit', 'round_limit')
        return dict(excluded=excluded,status='NO' if excluded else 'UNKNOWN',
                    reason=reason,checks=checks,rounds=rounds,seconds=perf_counter()-start,
                    resource_limited=limited, resource_reasons=[reason] if limited else [],
                    filtering_complete=not limited)
    if seconds is not None and seconds<=0:return finish(False,'time_limit')
    parent={};pins=[];matrices=[]
    def find(a):
        parent.setdefault(a,a)
        while parent[a]!=a:
            parent[a]=parent[parent[a]];a=parent[a]
        return a
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b:parent[b]=a
    for v,arcs in info['arcs'].items():
        neighbors=sorted({u for a,b,n in arcs for u in (a,b)})
        keys={tuple(sorted((a,b))):('pair',v,min(a,b),max(a,b)) for a,b in combinations(neighbors,2)}
        for key in keys.values():find(key)
        incoming={b:a for a,b,n in arcs};outgoing={a:b for a,b,n in arcs}
        for a,b,n in arcs:pins.append((keys[tuple(sorted((a,b)))],cosine(n)))
        for u in incoming.keys() & outgoing.keys():
            pair=tuple(sorted((incoming[u],outgoing[u])))
            union(keys[pair],('edge',min(v,u),max(v,u)))
        matrices.append((neighbors,keys))
    domains={find(k):FULL for k in parent}
    try:
        for key,value in pins:
            root=find(key);domains[root]=meet(domains[root],value)
        triples=[];quads=[]
        for neighbors,keys in matrices:
            def key(a,b):return find(keys[tuple(sorted((a,b)))])
            triples.extend((key(a,b),key(a,c),key(b,c)) for a,b,c in combinations(neighbors,3))
            quads.extend((key(a,b),key(a,c),key(a,d),key(b,c),key(b,d),key(c,d)) for a,b,c,d in combinations(neighbors,4))
        # Identical local constraints need only be visited once per round.
        triples=list(dict.fromkeys(triples));quads=list(dict.fromkeys(quads))
        changed=True
        while changed and (max_rounds is None or rounds < max_rounds):
            rounds+=1;changed=False
            for keys in triples:
                if deadline is not None and perf_counter()>=deadline:return finish(False,'time_limit')
                checks+=1
                a,b,c=(domains[k] for k in keys)
                if keys[0]!=keys[1] and keys[0]!=keys[2] and keys[1]!=keys[2]:
                    narrowed,reason=contract3(a,b,c)
                    if reason:return finish(True,reason)
                    if narrowed!=(a,b,c):
                        changed=True
                        domains.update(zip(keys,narrowed))
                    continue
                if det3(a,b,c)[1]<0:return finish(True,'negative_3x3_Gram_minor')
                for i in range(3):
                    z=keys[i];x,y=(domains[keys[j]] for j in range(3) if j!=i)
                    # z lies in xy +/- sqrt((1-x^2)(1-y^2)). Both signs retained.
                    radius=sqrt(mul(meet(sub(ONE,square(x)),(0,S)),meet(sub(ONE,square(y)),(0,S))))
                    centre=mul(x,y)
                    new=meet(domains[z],(centre[0]-radius[1],centre[1]+radius[1]))
                    if new!=domains[z]:changed=True;domains[z]=new
            for keys in quads:
                if deadline is not None and perf_counter()>=deadline:return finish(False,'time_limit')
                checks+=1
                lo,hi=det4(*(domains[k] for k in keys))
                if lo>0 or hi<0:return finish(True,'nonzero_4x4_Gram_determinant')
            if not changed:break
    except Impossible:return finish(True,'inconsistent_Gram_bounds')
    return finish(False,'round_limit' if changed else 'unresolved')
