"""Obstructions on the 30--5 edge of the heptagon Hp.

Read the stars at 30 and at the outer 5 starting with their shared edge.
For Q=(3,3,3), set x=(2t-1)tan(pi/30)/sqrt(3), the cosine of the
dihedral on 30--5. Strict folds give 0<t<1. At both extremes use the
continuous extension of the spherical quadrilateral transfer.
"""

from fractions import Fraction
from functools import cache

from flint import arb, ctx, fmpq

from parquet_hp_outer import edge_possible, sin_from_cos, spokes
from parquet_hp_q_six import BOXES
from parquet_hp_window import Q
from parquet_mixed_chains import quad_step
from parquet_trivalent_ring import dihedral_ball, trig_ball


# The remaining possibilities have a pentavalent middle 5. In these three
# intervals the 30--5 tip extends onto the 6--30 tip through the same face.
WINDOWS = tuple((Fraction(lo,10000),Fraction(hi,10000)) for lo,hi,_ in BOXES)


def propagated(label, state, cosine):
    result = quad_step(label, state, (cosine,sin_from_cos(cosine)), False)
    assert result is not None
    return result[0]


@cache
def q_folds(t, shoulder):
    kappa = (arb.pi()/30).tan()/arb(3).sqrt()
    x = (2*arb(fmpq(t.numerator,t.denominator))-1)*kappa
    y = -x if t in (0,1) else propagated(30,Q,x)
    z = propagated(5,(3,shoulder,3),x)
    return x,y,z


def equal_folds_close(z):
    """With equal marked folds, the two outer rays must make angle alpha_7."""
    cf,sf = trig_ball(5)
    ca,sa = trig_ball(3)
    # The two adjacent unit rays are (ca,sa*z,sa*sqrt(1-z^2)) and its
    # reflection about the vertical bisector of the base angle alpha_5.
    gap = ca*ca*cf + 2*ca*sa*sf*z - sa*sa*cf*z*z + sa*sa*(1-z*z)
    return gap.overlaps(trig_ball(7)[0])


def q_edge_possible(shoulder, lo, hi):
    # The two outgoing fold cosines y,z decrease with x, by the strict
    # spherical-quadrilateral transfer. Thus endpoint hulls enclose all folds.
    x,y,z = [a.union(b) for a,b in zip(q_folds(lo,shoulder), q_folds(hi,shoulder))]
    if shoulder == 5 and not equal_folds_close(z):
        return False
    at_30 = spokes(30,Q,x,y)[0]
    at_5 = spokes(5,(3,shoulder,3),x,z)[0]
    return edge_possible((3,3),3,shoulder,at_30,at_5)


def cover(shoulder, lo, hi, depth=0):
    if not q_edge_possible(shoulder,lo,hi):
        return 1
    if depth >= 50:
        raise ArithmeticError(('unresolved 30--5 interval',shoulder,lo,hi))
    mid = (lo+hi)/2
    return cover(shoulder,lo,mid,depth+1) + cover(shoulder,mid,hi,depth+1)


def certify():
    ctx.prec = 192
    # A is (3,6), read from the 5-side of the 30. Its two dihedrals
    # determine the 5-side spoke exactly as well.
    x = dihedral_ball(30,3,6)
    for shoulder in (4,5):
        state = (3,shoulder,3)
        z = propagated(5,state,x)
        assert not edge_possible((3,3),6,shoulder,dihedral_ball(3,6,30),
                                 spokes(5,state,x,z)[0])
    # The only all-tri/quad Q case has two (3,5,3) shoulders and center
    # (3,7,3). The cases with a pentavalent center have (3,4,3) shoulders.
    ordinary = cover(5,Fraction(0),Fraction(1))
    gaps = zip([Fraction(0), *(hi for _,hi in WINDOWS)],
               [*(lo for lo,_ in WINDOWS), Fraction(1)])
    pentavalent = sum(cover(4,lo,hi) for lo,hi in gaps)

    # The single asymmetric U-Q arm pins the Q-side entrance at
    # 92.0--92.1 degrees and has shoulder (3,4,3).
    lo,hi = Fraction(19,100),Fraction(22,100)
    xlo,xhi = q_folds(lo,4)[0],q_folds(hi,4)[0]
    assert xlo < (arb.pi()*921/1800).cos() < (arb.pi()*92/180).cos() < xhi
    assert cover(4,lo,hi)
    return {'all_quad_subintervals':ordinary,
            'pentavalent_subintervals_outside_windows':pentavalent}


if __name__ == '__main__':
    print(certify())
