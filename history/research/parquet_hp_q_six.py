"""Close three candidate H_p fold intervals at the 6--30 outer vertices.

The normalized t increases from 0 to 1 over the 5--30 fold cosine range
of the symmetric quadrivalent 30s with quadrivalent outer 5s (3,4,3).
"""

from flint import arb, ctx

from parquet_hp_outer import (
    ball, edge_possible, neighbors, pair_gap, sin_from_cos, spokes, words,
)
from parquet_hp_window import Q, quad_domain
from parquet_mixed_chains import Undecided, quad_step
from parquet_f6_outer_stars import three_sector_cosine
from parquet_trivalent_ring import trig_ball


# Endpoints in units of 1/10000 and closing label at the 30--5 triangle apex.
BOXES = ((75,85,9), (3240,3250,10), (9155,9165,11))
T = (3,3,3)
Z = (3,3,6,6)
FIVE = (3,4,3)


def propagate(label, state, cosine):
    step = quad_step(label, state, (cosine, sin_from_cos(cosine)), False)
    assert step is not None
    return step[0]


def excluded(x, n):
    y = propagate(30, Q, x)
    thirty = spokes(30, Q, x, y)
    five = spokes(5, FIVE, x, propagate(5, FIVE, x))
    at_five = edge_possible((3,3), 3, 4, thirty[0], five[0], details=True)
    if not at_five:
        return True
    if at_five != [(T,3,4)]:
        return False
    # The known angles at the 30--5 apex sum to 210 degrees. Two missing
    # sectors could only both be 60 degrees. The actual gap exceeds 120.
    gap = three_sector_cosine(3,4,thirty[0],five[0])
    if not gap < trig_ball(6)[0]:
        return False
    if not (gap > trig_ball(n+1)[0] and gap < trig_ball(n-1)[0]):
        return False
    assert neighbors(n) == {n}
    if not gap.overlaps(trig_ball(n)[0]):
        return True
    for m in (3,4,5):
        state = (3,m,3)
        six = spokes(6,state,y,propagate(6,state,y))
        possible = edge_possible((3,3),3,m,thirty[1],six[0],details=True)
        for w,a,b in possible:
            # The two neighbors of the base label 3 in the face between the
            # 30's spokes both have label 3. This forces a triangle.
            if a != 3:
                return False
            assert [f for f in words(3,3) if f[-1] == 3] == [T]
            # Its opposite edge carries the n-face to the new corner.
            # Labels n,3,3,b (triangle), or n,3,6 (trapezoid) leave less
            # than 60 degrees. The n-face must close the entire gap.
            if w == T:
                far_gap = three_sector_cosine(3,b,thirty[1],six[0])
            else:
                assert w == Z
                far_gap = pair_gap(3,6,thirty[1])
            if far_gap.overlaps(trig_ball(n)[0]):
                return False
    return True


def certify():
    ctx.prec = 192
    lo,hi = map(ball,quad_domain(30,Q))

    def cover(p,q,n,depth=0):
        try:
            if excluded(lo + (hi-lo)*p.union(q),n):
                return 1
        except Undecided:
            pass
        if depth >= 20:
            raise ArithmeticError((p,q,n))
        mid = (p+q)/2
        return cover(p,mid,n,depth+1) + cover(mid,q,n,depth+1)

    return [cover(arb(p)/10000,arb(q)/10000,n) for p,q,n in BOXES]


if __name__ == '__main__':
    print(certify())
