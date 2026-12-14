"""Certify that the e3 neighbor of the F6 belt cannot be a triangle.

At its apex the angles in the left and right adjoining faces are L and R.
Their bounding unit rays, directed away from the apex, form an angle t.
Degree 3 requires t=0, degree 4 requires t to be an allowed sector angle,
and degree 5 requires t to be no greater than the sum of the two remaining
sector angles. The calculation below uses rigorous Arb enclosures.
"""

import json

from flint import arb, ctx

from parquet_mixed_chains import quad_step
from parquet_trivalent_ring import trig_ball
from parquet_trivalent_survey import NEIGHBORS


def spoke_cosines():
    # At v3 the triangle uses the departing spoke, at v4 the arriving
    # spoke. The spherical cosine rule in the diagonal triangle of the
    # corresponding four-valent link gives the two spoke dihedrals.
    fold = (arb(0), arb(1))
    fold_2 = quad_step(6, (4, 3, 3), fold, False)
    fold_3 = quad_step(6, (3, 4, 3), fold_2, False)
    fold_4 = quad_step(30, (3, 3, 3), fold_3, False)
    c3, s3 = trig_ball(3)
    c4, s4 = trig_ball(4)
    c6, s6 = trig_ball(6)
    c30, s30 = trig_ball(30)
    left = (c3*c6 + s3*fold_2[0]*s6 - c3*c4) / (s3*s4)
    right = (c3*c30 + s3*fold_4[0]*s30 - c3*c3) / (s3*s3)
    return left, right


def certify():
    ctx.prec = 160
    x, y = spoke_cosines()
    sx, sy = (1-x*x).sqrt(), (1-y*y).sqrt()
    c, s = trig_ball(3)
    assert NEIGHBORS[4] == {4, 12} and NEIGHBORS[3] == {3, 6, 12, 30}
    rows = []
    for left in sorted(NEIGHBORS[4]):
        for right in sorted(NEIGHBORS[3]):
            cl, sl = trig_ball(left)
            cr, sr = trig_ball(right)
            # Use the two edges of the triangle at the apex as base rays.
            # Revolving through the adjacent angles L,R in their known
            # face planes determines the other boundary ray in each face.
            cosine = c*cl*cr + s*(cl*sr*y + sl*cr*x) + sl*sr*(sx*sy-c*x*y)
            assert cosine < 1                           # Degree 3 fails.
            # All eight values have t < alpha_12, so every higher label
            # is excluded independently of the global order cutoff.
            assert cosine > trig_ball(12)[0]
            assert all(not cosine.overlaps(trig_ball(n)[0]) for n in range(3, 12))
            if (left, right) == (4, 3):
                # The only case with room for five sectors has two
                # equilateral-triangle angles left. Their arcs total 120°.
                assert cosine < trig_ball(6)[0]         # t > 120°.
            rows.append({"neighbor_labels": [left, right],
                         "remaining_angle_degrees_approx": float(cosine.acos()*180/arb.pi())})
    return {
        "edge": [3, 4],
        "triangle_spoke_dihedrals_degrees_approx": [float(n.acos()*180/arb.pi()) for n in (x,y)],
        "apex_completions": 0,
        "comparisons": rows,
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
