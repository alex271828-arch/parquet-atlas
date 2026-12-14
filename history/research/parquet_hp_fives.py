"""Degree-five links on the three consecutive 5s of H_p.

The two external folds entering this chain from nonupright 30s are contained
in [86.5,93.5] degrees. We deliberately allow them to be independent. A 5-corner cannot carry a label above 60. The only possible additional
sector in degree three would have to exceed 60 degrees for the triangle
inequality, but 90 degrees already violates positive defect. Higher degrees
violate defect immediately. Angle boxes are certified by Arb comparisons.
"""
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement

from flint import arb, ctx, fmpq

from parquet_f_cap_witnesses import cross, dot
from parquet_heptagon_belt import extensions
from parquet_mixed_chains import REAL, edge_admits, four_states, quad_step
from parquet_mixed_edge_ranges import edges
from parquet_trivalent_ring import dihedral_ball, stars, trig_ball

PENTA = (3,3,3,3)
# Ranges have rational endpoints in degrees. An upper bound of 180 below
# is used as a closed enclosure; all actual interior folds are < 180 degrees.
ARM = {
    (3,3,3): (Fraction('106.6'),Fraction('110.6')),
    (3,4,3): (Fraction('145.07'),Fraction('146.91')),
    (3,5,3): (Fraction('166.0'),Fraction('167.8')),
    (6,3,3): (Fraction(178),Fraction(180)),
    PENTA: (Fraction('178.28'),Fraction(180)),
}
ENTER = (Fraction('86.5'),Fraction('93.5'))


@cache
def trig_bounds(lo,hi):
    def angle(q):
        return arb.pi() * fmpq(q.numerator,180*q.denominator)
    z = angle(lo).union(angle(hi))
    return z.cos(), z.sin()


def bisect(pair):
    lo, hi = pair
    mid = (lo + hi)/2
    return (lo,mid), (mid,hi)


def certify_box(box, predicate, depth=0):
    """Subdivide until predicate rigorously verifies the whole box."""
    if predicate(*box):
        return
    if depth >= 50:
        raise ArithmeticError(('unresolved box',box,predicate))
    i = max(range(len(box)), key=lambda j: box[j][1] - box[j][0])
    for part in bisect(box[i]):
        certify_box(box[:i]+(part,)+box[i+1:],predicate,depth+1)


def positive_sqrt(x):
    # Called for the portion of an interval at which the radicand is >= 0.
    lo = x.lower().sqrt() if x>0 else arb(0)
    return lo.union(x.upper().sqrt())


def supporting(rays):
    n = len(rays)
    return [dot(cross(a,rays[(i+1)%n]),rays[j])
            for i,a in enumerate(rays) for j in range(n)
            if j not in (i,(i+1)%n)]


def geometry(a,c,xd,yd):
    cf,sf = trig_ball(5)
    ca,sa = trig_ball(a)
    cc,sc = trig_ball(c)
    x, sx = trig_bounds(*xd)
    y, sy = trig_bounds(*yd)
    u = (1, 0, 0)
    v = (cf, sf, 0)
    w=(ca,sa*x,sa*sx)
    z=(cc*cf+sc*y*sf,cc*sf-sc*y*cf,sc*sy)
    return u,v,z,w


def pentagon(x,y):
    """Strict incidence and convexity at fixed folds; None on undecided boxes."""
    u,v,z,w = geometry(3,3,x,y)
    d=dot(z,w)
    if d < -arb(1)/2 or d > 1:
        return False
    # k is the unit ray 60 degrees from z,w, scaled by a positive
    # quantity. The sign of w cross z is selected by det(z,k,w)>0.
    A = positive_sqrt(1 - d)
    B = positive_sqrt(2 + 4*d)
    k=tuple(A*(a+b) + B*c for a,b,c in zip(w,z,cross(w,z)))
    tests=supporting((u,v,z,k,w))
    if any(t < 0 for t in tests):
        return False
    if d > -arb(1)/2 and d < 1 and all(t > 0 for t in tests):
        # The sum of the five inward normals is strictly positive on every
        # ray, so the convex cycle is contained in an open hemisphere.
        return True
    return None


def ordinary_link_excluded(state,x,y):
    """A necessary equality or strict support inequality fails over the box."""
    if len(state)==2:
        a,b=state
        return (not trig_bounds(*x)[0].overlaps(dihedral_ball(5,a,b))
                or not trig_bounds(*y)[0].overlaps(dihedral_ball(5,b,a)))
    a,m,c=state
    u,v,z,w=geometry(a,c,x,y)
    return (not dot(w,z).overlaps(trig_ball(m)[0])
            or any(t<0 for t in supporting((u,v,z,w))))


def arm_enclosed(state,x):
    # The unique convex branch of the spherical quadrilateral transfer.
    # Test the output direction via oriented determinants at the two range
    # endpoints, regular even when the fold approaches 180 degrees.
    a,b,c=state
    cf, sf = trig_ball(5)
    ca, sa = trig_ball(a)
    cb, _ = trig_ball(b)
    cc, sc = trig_ball(c)
    X,Y=trig_bounds(*x)
    t=ca*cf+sa*X*sf
    ell = (ca - t*cf)/sf
    h = sa*Y
    p = (cb - t*cc)/sc
    norm = ell*ell + h*h
    D = norm - p*p
    if D < 0:
        return True
    g=positive_sqrt(D)
    out_x = ell*p - h*g
    out_y = h*p + ell*g
    if out_y < 0:
        return True
    low,high=ARM[state]
    cl,sl=trig_bounds(low,low)
    ch,sh=trig_bounds(high,high)
    return (cl*out_y-sl*out_x>0 and
            (high == 180 or sh*out_x-ch*out_y > 0))


def certify_nonright():
    # Exact edge dictionary produces these four ordinary options, with
    # their near-30 endpoint oriented toward the central pentagon angle.
    states = {(3,6),(6,3),(3,3,3)}
    ordinary = {a for s in states for a in edges(30,5)[s]}
    assert ordinary == set(ARM) - {PENTA}
    assert all((3,4,3) in edges(30,5)[s] for s in states)
    assert quad_step(5,(3,4,3),trig_bounds(*ENTER),False) is not None
    for s in ordinary:
        certify_box((ENTER,),lambda x:arm_enclosed(s,x))
    # The normal triangle area for a 5-pentagon exceeds its defect
    # pi/15 if the second fold is <=160 degrees and the first <=93.5.
    v=arb.pi()/180
    z=(v*43.25).tan()*(v*10).tan()
    c,s=trig_ball(5)
    assert 2*(s*z/(1-c*z)).atan()>arb.pi()/15
    certify_box((ENTER,(Fraction(160),ARM[PENTA][0])),
                lambda x,y:pentagon(x,y) is False)

    survivors=[]
    for (l,x),(r,y) in combinations_with_replacement(ARM.items(),2):
        # Every ordinary nonupright arm ends in label 3.
        if l==PENTA or r==PENTA:
            for st in stars(5)+four_states(5):
                if edge_admits(3,st[0]) and edge_admits(st[-1],3):
                    certify_box((x,y),lambda xx,yy:ordinary_link_excluded(st,xx,yy))
        both4=l==r==(3,4,3)
        certify_box((x,y),lambda xx,yy:pentagon(xx,yy) is both4)
        if both4:
            survivors.append((l, PENTA, r))
    return survivors


def certify_asymmetric():
    """U on the left, Q on the right; the 6-side matching pins Q."""
    # The Q-state 6-side certificate pins the fold entering the Q 5 arm
    # at ~92.02905 degrees; the rational enclosure is sufficient here.
    qin=(Fraction('92.0'),Fraction('92.1'))
    tighter=(Fraction('178.6'),Fraction(180))
    certify_box((qin,(ARM[PENTA][0],tighter[0])),
                lambda x,y:pentagon(x,y) is False)
    xr = (Fraction(90), Fraction(90))
    xt = (Fraction('144.73'), Fraction('144.74'))
    cd=-(arb(2)/3).sqrt()
    assert trig_bounds(xt[0],xt[0])[0] > cd > trig_bounds(xt[1],xt[1])[0]
    result=[]
    allowed_right = ARM.copy()
    allowed_right[PENTA] = tighter
    for l,x in [((4,4),xr), ((4,3,3),xt)]:
        for r,y in allowed_right.items():
            if r==PENTA:
                # In the right-angled U arm the exact on-boundary solution
                # with outgoing 180 degrees is discarded in extensions().
                if l==(4,4):
                    menu=[s for s,_ in extensions(5,l,(REAL(0),REAL(1)))]
                else:
                    menu=stars(5)+four_states(5)
                for st in menu:
                    if edge_admits(l[-1],st[0]) and edge_admits(st[-1],3):
                        certify_box((x,y),lambda xx,yy:ordinary_link_excluded(st,xx,yy))
            if edge_admits(l[-1],3):
                live = r==(3,4,3)
                certify_box((x,y),lambda xx,yy:pentagon(xx,yy) is live)
                if live:
                    result.append((l, PENTA, r))
    return result


if __name__ == "__main__":
    ctx.prec=192
    print("Two nonupright 30s:",certify_nonright())
    print("One upright 30:",certify_asymmetric())
