"""Certify the central 30,3,30 window of H=(3,30,5,5,5,30).

The adjacent 5 on either side of the window is used in the degree-five
test. Vertices are strict convex corners. The returned states run in
cyclic order, omitting the sector belonging to H itself.
"""

from itertools import product

from flint import arb, ctx, fmpq

from parquet_all_four import compatible, quad_stars
from parquet_mixed_edge_ranges import edges, projected_interval
from parquet_trivalent_ring import dihedral_ball, stars, trig_ball


def gap_cosine(a, c, x, y):
    """Cosine between the two outgoing rays beside H's 60-degree sector."""
    ca, sa = trig_ball(a)
    cc, sc = trig_ball(c)
    cf, sf = trig_ball(3)
    sx, sy = (1 - x*x).sqrt(), (1 - y*y).sqrt()
    return ca*cf*cc + sf*(ca*sc*y + sa*cc*x) + sa*sc*(sx*sy - cf*x*y)


def certify():
    ctx.prec = 192
    # 168 + 135 + 60 > 360, so no incident label at a 30 exceeds 7.
    sides = stars(30) + list(quad_stars(30))
    assert set(sides) == {(3, 6), (6, 3), (3, 7), (7, 3), (4, 4), (3, 3, 3)}
    folds = {}
    for side in sides:  # listed from the edge facing the central 3 outward
        lo, hi = projected_interval(30, side)
        folds[side] = lo.union(hi)

    middle = stars(3) + list(quad_stars(3))
    survivors = []
    for left, right in product(sides, repeat=2):
        x, y = folds[left], folds[right]
        if compatible(left[0], 3) and compatible(right[0], 3):
            # An n>60 cannot occur beside the central face edge: an n-face
            # is equiangular and would put this label also at a 30. In
            # degree four, a corner-only n>60 forces (3;3,n,3) by defect.
            assert gap_cosine(3, 3, x, y) > trig_ball(60)[0]
        for state in middle:
            a, c = state[0], state[-1]
            if not (compatible(left[0], a) and compatible(right[0], c)):
                continue
            if len(state) == 2:
                if not (dihedral_ball(3, a, c).overlaps(x)
                        and dihedral_ball(3, c, a).overlaps(y)):
                    continue
            elif not gap_cosine(a, c, x, y).overlaps(trig_ball(state[1])[0]):
                continue
            survivors.append((left[::-1], state, right))

    # In degree five at the central 3 every sector is 3,4 or 5; the
    # angular defect is at most pi/3. A nearby 7 would have to pair with
    # another 7 by the face-word dictionary. A far 7 cannot extend to
    # the adjacent 5: degree five at that 5 would give four 3s, and
    # degrees three/four fail the exact common-edge fold test. Its
    # label cutoff is harmless: 108+60<174, and 108+90+174>360.
    assert not edges(30, 5)[(3, 7)]
    side_options = [s for s in sides if s != (3, 7)
                    and any(compatible(s[0], n) for n in (3, 4, 5))]
    assert set(side_options) == {(3, 6), (6, 3), (4, 4), (3, 3, 3)}
    assert all(folds[s] > arb.cos_pi_fmpq(fmpq(94, 180)) for s in side_options)
    # In the spherical normal pentagon, the triangle at the normal to H
    # has included angle 120 degrees and both adjacent sides >86 degrees.
    # Its area grows in both lengths. The lower bound exceeds the defect.
    z = (43*arb.pi()/180).tan()**2
    a = fmpq(2, 3)
    area = 2*(arb.sin_pi_fmpq(a)*z/(1 + arb.cos_pi_fmpq(a)*z)).atan()
    assert area > arb.pi()/3

    upright = ((4, 4),)*3
    assert survivors == [upright]
    return upright


if __name__ == "__main__":
    print(certify())
