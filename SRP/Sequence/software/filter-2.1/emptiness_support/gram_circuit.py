"""Outward Gram-minor projection and the alternating four-star circuit identity."""
import collections
import functools
from flint import arb, ctx, fmpq

S=1<<37
ANY=((-S,S),)
with ctx.workprec(120):
    ANGLE={3:arb(1)/2,4:arb(0),5:(1-arb(5).sqrt())/4,6:-arb(1)/2}
    ANGLE.update({n: -(2*arb.pi()/n).cos() for n in range(7, 12)})


def enc(v):
    if not v.is_finite():
        return -S,S
    low = max(-S, int((v.lower().fmpq()*S).floor()))
    high = min(S, int((v.upper().fmpq()*S).ceil()))
    return (low, high) if low <= high else None


@functools.lru_cache(16384)
def ball(v):return arb(fmpq(v[0],S)).union(arb(fmpq(v[1],S)))
def interval(v):return ANGLE[v[1]] if v[0]=='s' else ball(v)
def merge(xs):
    out=[]
    for a,b in sorted(set(x for x in xs if x is not None)):
        if out and a<=out[-1][1]+1:out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:out.append((a,b))
    return tuple(out) if len(out)<=40 else ((out[0][0],out[-1][1]),)
def meet(a,b):
    # Exact intersection of the two unions on the dyadic lattice.
    return merge((max(x,p),min(y,q)) for x,y in a for p,q in b if x<=q and p<=y)
@functools.lru_cache(maxsize=32768)
def solve_minor(a,b,c,d,e):
    # P.Q=a, P.R=b, Q.R=c, S.Q=d, S.R=e; determine P.S.
    a,b,c,d,e=map(interval,(a,b,c,d,e))
    den=1-c*c
    if not den>0:return ANY
    p=den-a*a-b*b+2*a*b*c;q=den-d*d-e*e+2*d*e*c
    if p<0 or q<0:return ()
    rad=(p.nonnegative_part()*q.nonnegative_part()).sqrt()
    center=a*d+b*e-c*(a*e+b*d)
    return merge(enc((center+sg*rad)/den) for sg in (-1,1))


@functools.lru_cache(8192)
def equal_projections(a, b, axis):
    """Product of distinct unit rays with equal projections on a common plane."""
    a, b, t = map(interval, (a, b, axis))
    den = 1 - t*t
    if not den > 0:
        return ANY
    result = enc(2 * (a*a + b*b - 2*a*b*t) / den - 1)
    return () if result is None else (result,)


def graphs(pairs):
    G=collections.defaultdict(list)
    for x,y,s in pairs:
        a,b,c,d=s
        if a==c and b==d:
            v=ANGLE[a]+ANGLE[b]
            if v.contains(0):continue
            val=v*v;G[x].append((y,val));G[y].append((x,val))
    return G
def odd_pins(G):
    # 1+x_i = coeff_i * t^(sig_i). An odd circuit fixes t^2.
    seen=set()
    for root in G:
        if root in seen:continue
        coeff={root:(arb(1),1)};q=[root];seed=None
        for i in q:
            a,s=coeff[i]
            for j,val in G[i]:
                if j not in coeff:coeff[j]=(val/a,-s);q.append(j)
                else:
                    b,ss=coeff[j]
                    if ss==s and seed is None:
                        seed=(val/(a*b) if s==1 else (a*b)/val).sqrt()
        seen.update(q)
        if seed is not None and seed>0:
            for i,(a,s) in coeff.items():yield i,enc((a*seed if s==1 else a/seed)-1)
