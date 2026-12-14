"""Admissible 5--30--6 / 6--30--5 ends of Hp=(6,6,30,5,5,5,30).

Both arms are read from the outer 5 toward the common 6--6 edge.
Folds are represented by their cosines in the real algebraic numbers.
"""

from functools import cache
from itertools import combinations_with_replacement

from flint import arb, ctx
from flint.types._gr import gr_real_arb_ctx

from parquet_mixed_chains import REAL, edge_admits, quad_step, tri_cos, trig
from parquet_mixed_edge_ranges import edges, quad_constraints
from parquet_trivalent_ring import dihedral_ball, trig_ball


U = (4, 4)
A = (3, 6)
B = (6, 3)
Q = (3, 3, 3)
RIGHT = REAL(0)
TILTED = -(REAL(2)/3).sqrt()


def sine(cosine):
    return (1 - cosine*cosine).sqrt()


def transfer(label, state, cosine):
    """Cosine at the other endpoint of the marked sector, for a strict link."""
    result = quad_step(label, state, (cosine, sine(cosine)), True)
    assert result is not None
    return result[0]


@cache
def quad_domain(label, state):
    """Exact endpoints of the open interval for the incoming fold cosine."""
    low, high = REAL(-1), REAL(1)
    for intercept, slope in quad_constraints(label, state, lambda n:trig(n,True)):
        if REAL.gt(slope,0):
            value = -intercept/slope
            if REAL.gt(value,low):
                low = value
        elif REAL.lt(slope,0):
            value = -intercept/slope
            if REAL.lt(value,high):
                high = value
        else:
            assert REAL.gt(intercept,0)
    assert REAL.lt(low,high)
    return low, high


def boundary_transfer(label, state, x):
    """Continuous extension of the convex four-link transfer to its endpoints."""
    low, high = quad_domain(label,state)
    if x == low:
        return quad_domain(label,state[::-1])[1]
    if x == high:
        return quad_domain(label,state[::-1])[0]
    assert REAL.lt(low,x) and REAL.lt(x,high)
    return transfer(label,state,x)


def face_5_fold(six_state, thirty_state, fold):
    """Undo the two quadrilateral transfers on an arm starting with Q."""
    near_30 = transfer(6,six_state[::-1],fold)
    return transfer(30,thirty_state[::-1],near_30)


@cache
def arm_domains():
    ctx.prec=192
    # A 30 has angles at most 7 and allows only the following alternatives
    # before joining the 5 and 6. The (3,7) 30-state cannot enter a 6.
    # (7,3) would require a 7 at the 5, so even degree five cannot help:
    # at a degree-five 5 the four remaining angles are all 60 degrees.
    assert not edges(30,6)[(3,7)] and not edges(30,5)[(3,7)]
    domains={}
    qlo,qhi=quad_domain(30,Q)
    for s30 in (A,B,U,Q):
        for s6 in edges(30,6)[s30]:
            if s30!=Q:
                x=tri_cos(30,s30[-1],s30[0],True)
                y=tri_cos(6,s6[-1],s6[0],True) if len(s6)==2 else transfer(6,s6,x)
                domains[s30,s6]=(y,y)
            else:
                # x spans the full open interval at the quad-30. The
                # spherical four-bar transfer is strictly decreasing
                # for convex links; see the determinant argument below.
                low,high=quad_domain(6,s6)
                assert not REAL.lt(qlo,low) and not REAL.gt(qhi,high)
                domains[s30,s6]=(boundary_transfer(6,s6,qhi),boundary_transfer(6,s6,qlo))

    # No large label escaped the mixed edge tests. At a 6 any n>60 forces
    # trivalence with a 3. Such an n-face is equiangular and must cover
    # the 6--6 edge; the fold cosine at the 6--30 edge then falls below
    # (1-4*cos(2*pi/60))/3, impossible for every 30-state.
    limit=(1+4*trig_ball(60)[0])/3
    assert all(dihedral_ball(30,*s)>limit for s in (A,B,U,(3,7),(7,3)))
    # The same quad-30 fold interval endpoints equal the two tri-30 folds.
    assert qlo==tri_cos(30,3,6,True) and qhi==tri_cos(30,6,3,True)
    assert len(domains)==11
    return domains


def certify():
    """Return feasible arm pairs and incoming 5-folds (None means a free fold)."""
    # To see strict decrease, in a spherical quadrilateral u,v,z,w with
    # sides fixed, differentiate w(L).z(R)=const with respect to its two
    # adjacent interior dihedrals. The partials det(u,w,z) and det(v,w,z)
    # have the same nonzero sign by strict convexity, so dR/dL<0. Swapping
    # the order of the three labels gives the inverse. This remains true
    # for the two cosines, which both decrease with their angles.
    domains=arm_domains()
    pairs=[]
    for left,right in combinations_with_replacement(domains,2):
        if not edge_admits(left[1][-1],right[1][-1]):
            continue
        a,b=domains[left]
        c,d=domains[right]
        if a==b and c==d:
            if a!=c:
                continue
        elif a==b:
            if not (REAL.lt(c,a) and REAL.lt(a,d)):
                continue
        elif c==d:
            if not (REAL.lt(a,c) and REAL.lt(c,b)):
                continue
        elif not (REAL.lt(a,d) and REAL.lt(c,b)):
            continue
        if left==right and left[0]==Q:
            pairs.append((left,right,None,None))
        else:
            common=a if a==b else c
            folds=[]
            for s30,s6 in (left,right):
                if s30==Q:
                    folds.append(face_5_fold(s6,s30,common))
                else:
                    folds.append(tri_cos(30,s30[0],s30[-1],True))
            pairs.append((left,right,*folds))
    mixed=[(left,right) for left,right,_,_ in pairs if left!=right]
    assert mixed==[((U,(4,3,3)),(Q,(3,4,3)))]
    assert len(pairs)==12
    return pairs


if __name__=="__main__":
    for left,right,x,y in certify():
        print(left,right,'free equal folds' if x is None else 'fixed folds')


def _maximum(a,b):
    return a if REAL.gt(a,b) else b


def _minimum(a,b):
    return a if REAL.lt(a,b) else b


def free_quad_centers():
    """Enumerate 5-run stars with no pentavalent corner for all three Q-Q branches.

    The outer 5 stars are given inward. The middle one is read from left
    to right. Each returned assignment has one value of the free cosine.
    """
    from itertools import product
    from parquet_mixed_chains import four_states
    from parquet_trivalent_ring import stars

    arm_domains()
    balls=gr_real_arb_ctx.new(192)
    def ball(x):
        return arb(repr(balls(x)))
    lo,hi=quad_domain(30,Q)
    arms=edges(30,5)[Q]
    assert set(arms)=={(3,3,3),(3,4,3),(3,5,3),(6,3,3)}
    ybounds={}
    for arm in arms:
        a,b=quad_domain(5,arm)
        assert not REAL.lt(lo,a) and not REAL.gt(hi,b)
        ybounds[arm]=(boundary_transfer(5,arm,hi),boundary_transfer(5,arm,lo))
    admitted=[]
    for left,right in product(arms, repeat=2):
        a,b=ybounds[left]
        c,d=ybounds[right]
        for mid in stars(5)+four_states(5):
            if not edge_admits(left[-1],mid[0]) or not edge_admits(mid[-1],right[-1]):
                continue
            code=(left,mid,right)
            if code>(right,mid[::-1],left):
                continue
            if len(mid)==2:
                y=tri_cos(5,*mid,True)
                z=tri_cos(5,*mid[::-1],True)
                if REAL.lt(a,y) and REAL.lt(y,b) and REAL.lt(c,z) and REAL.lt(z,d):
                    t=transfer(5,left[::-1],y)
                    if transfer(5,right,t)==z:
                        admitted.append(code)
                continue
            # C(y), the center transfer from the left 5's outgoing cosine,
            # decreases. The outgoing cosine from the right 5 instead
            # increases with y (inverse left followed by right). A crossing
            # exists uniquely iff the signed gap changes from + to - in
            # their open common domain.
            p0,q0=quad_domain(5,mid)
            p,q=_maximum(a,p0),_minimum(b,q0)
            if not REAL.lt(p,q):
                continue
            def right_at(y):
                if left==right:
                    return y
                if y==a:
                    return c
                if y==b:
                    return d
                return boundary_transfer(5,right,boundary_transfer(5,left[::-1],y))
            def outer_ball(state,x):
                result=quad_step(5,state,(x,sine(x)),False)
                assert result is not None
                return result[0]
            def compare(y):
                if y==p0 or y==q0:
                    central=ball(boundary_transfer(5,mid,y))
                else:
                    central=outer_ball(mid,ball(y))
                if left==right or y==a or y==b:
                    other=ball(right_at(y))
                else:
                    other=outer_ball(right,outer_ball(left[::-1],ball(y)))
                if central>other:
                    return 1
                if central<other:
                    return -1
                exact=boundary_transfer(5,mid,y)-right_at(y)
                return 1 if REAL.gt(exact,0) else (-1 if REAL.lt(exact,0) else 0)
            if compare(p)>0 and compare(q)<0:
                admitted.append(code)
    return admitted
