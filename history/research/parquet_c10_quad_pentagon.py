"""Pass-10 D^5: extend the pentagon atop a basal Z by one more vertex."""
from functools import cache
from fractions import Fraction as F
from itertools import groupby

from flint import arb, fmpq
from parquet_c10_dimer_rim import lo, hi, ends
from parquet_c10_quad import D, LABELS, angular_sums
from parquet_f_cap_witnesses import add,cross,dot,scale,sub
from parquet_gj_angle_checks import angle,c,s
from parquet_hp_outer import ball
from parquet_mixed_chains import quad_step,Undecided

def root(x):
    return x.nonnegative_part().sqrt()

def circles(a,b,ca,cb):
    """Unit vectors having prescribed scalar products with a and b."""
    g=dot(a,b)
    den=1-g*g
    if not den>0:return None
    n=scale(sub(b,scale(a,g)),1/root(den))
    q=(cb-ca*g)/root(den)
    delta=1-ca*ca-q*q
    if delta<0:return []
    mid=add(scale(a,ca),scale(n,q))
    off=scale(cross(a,n),root(delta))
    return (add(mid,off),sub(mid,off))

@cache
def fold(t):
    x=ball(lo)+(ball(hi)-ball(lo))*fmpq(t.numerator,t.denominator)
    try: result=quad_step(10,D,(x,root(1-x*x)),False)
    except Undecided: result=None
    return (x,result[0]) if result is not None else ends(t)

@cache
def cos(k): return ball(c(k))
@cache
def sin(k): return ball(s(k))
@cache
def minimum_cos(j):
    angles=angular_sums(2-angle(5)-angle(3)-angle(j))
    if not angles:return arb(1)
    q=max(angles)
    return arb.cos_pi_fmpq(fmpq(q.numerator,q.denominator))

def supports(n,vectors):
    dots=[dot(n,t) for t in vectors]
    return not (any(t>0 for t in dots) and any(t<0 for t in dots))

@cache
def second_corner(a,b):
    """Possible (corner label, 'single'/'split', horizontal label) at L.

    None is conservative when the fold interval is too wide. Only applies to
    a basal Z station, with its forced pentagon across the short edge. The
    two 60-degree corners on the pentagon's sides are justified in the note.
    """
    x,y=[p.union(q) for p,q in zip(fold(a),fold(b))]
    h=arb(1)/2
    H=h,sin(3)*x,sin(3)*root(1-x*x)
    L=sin(10)*y,-cos(10)*y,root(1-y*y)
    e=(arb(1),arb(0),arb(0));r=(cos(10),sin(10),arb(0))
    u=sub(L,H)
    tip=circles(e,u,cos(5),h)
    if tip is None:return None
    out=set()
    for z in tip:
        if not supports(cross(e,z),(scale(H,-1),u)) or not supports(cross(u,z),(scale(H,-1),e)):continue
        next5=sub(e,scale(z,2*cos(5)))
        for k in (3,6):
            p=sub(z,scale(u,h+cos(k)))
            cr=dot(p,r)
            for last in LABELS:
                if angle(last)>=2-angle(4)-angle(3)-angle(k) or not cr.overlaps(cos(last)):continue
                if k==6:
                    # At the far endpoint of the L-edge, F is a trapezoid
                    # and contributes a 6; the adjacent upper face must
                    # contribute 3 there, else the exterior gap exceeds 108
                    # with strict remaining sum <120. Retain the 3 case.
                    # When p=z, G's possible 6 sector at U has outgoing
                    # r, and F's other ray at U is z-u. Their gap must
                    # then be <=108 degrees. Flag only when excluded.
                    far_six = dot(r,sub(z,u))
                    out.add((6,'single',last))
                    if not far_six<cos(5):
                        out.add((6,'far-six-unchecked',last))
                    continue
                for j in ((3,6) if last in (3,6) else (last,)):
                    v=sub(scale(sub(r,scale(p,cos(last))),sin(j)/sin(last)),scale(p,cos(j)))
                    if not dot(v,next5)<minimum_cos(j):
                        out.add((3,'single',last))
            if k==6:continue
            rays=circles(p,r,h,h)
            if rays is None:return None
            for w in rays:
                old=(scale(u,-1),scale(L,-1),r,p)
                if not supports(cross(p,w),old) or not supports(cross(r,w),old):continue
                for j in (3,6):
                    v=sub(w,scale(p,h+cos(j)))
                    if not dot(v,next5)<minimum_cos(j):
                        out.add((3,'split',3))
    return out

def census():
    from parquet_z_3344_paired_anchors import save
    from parquet_z_trivalent_totals import OUT
    groups=[]
    for k,g in groupby(range(1350,1620),key=lambda i:second_corner(F(i,8192),F(i+1,8192))):
        sl=list(g)
        assert k is not None
        groups.append([sl[0],sl[-1],sorted(k)])
    assert groups==[[1350,1600,[]],[1601,1602,[(6,'single',3)]],[1603,1619,[]]]
    # On the singleton branch the projection of the outgoing UQ along
    # the rectangle edge is 1/2+E<0. Opposite ends give opposite projections.
    assert cos(10)+arb(1)/2<0
    result=dict(belt=2,normalized_denominator=8192,verified_blocks=groups,
                branch='for a basal Z; middle faces triangle, top pentagon enforced',
                special='no two such Z stations can flank one rectangle')
    save(OUT/'parquet-c10-dimer-pentagon-tip.json',result)
    return result

if __name__=='__main__':
    from flint import ctx
    with ctx.workprec(192):print(census(),flush=True)
