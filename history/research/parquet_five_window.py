"""Exclude a degree-five corner from the 30,5,30 window of the nine-sided face.

The least polygon angle is 60 degrees. Strictly positive vertex curvature
forces the marked corner to be 5, and all four neighboring angles to be 60.
The normal polygon of that vertex therefore has area pi/15. Its triangle at
the normal of the marked face has included angle 2*pi/5 and sides equal to
the exterior folds on the two belt edges. Either adjoining 30-corner gives
a lower bound for each of those sides. All areas below are in steradians.
"""

import json

from flint import arb, ctx, fmpq

from parquet_all_four import quad_stars
from parquet_trivalent_ring import dihedral_ball, stars


def certify():
    ctx.prec = 160
    pi = arb.pi()
    # In a quadrivalent 30-corner, AB=168 and AD=DC=CB=60 in its
    # spherical link. BD<120. The cosine law in ABD gives
    # cos(BAD)>-tan(6 degrees)/sqrt(3), likewise at B.
    # The menu at 30 is complete without a global label cutoff: a label
    # n >= 8 would contribute >=135 degrees, and 168+135+60 exceeds 360.
    assert list(quad_stars(30)) == [(3, 3, 3)]
    trivalent = stars(30)
    assert set(trivalent) == {(3, 6), (6, 3), (3, 7), (7, 3), (4, 4)}
    quad_cos_bound = -((pi / 30).tan()) / arb(3).sqrt()
    min_cos = dihedral_ball(30, 3, 7)
    assert quad_cos_bound > min_cos
    assert all(dihedral_ball(30, *s) > min_cos for s in trivalent if s != (3, 7))
    exterior = (-min_cos).acos()
    assert exterior > 2*pi/9  # Both sides of the normal polygon exceed 40 degrees.

    # For a spherical triangle with included angle a and adjacent sides x,y,
    # tan(area/2) = sin(a)*z / (1+cos(a)*z), z=tan(x/2)*tan(y/2).
    # This is strictly increasing in either side for a=72 degrees.
    z = (exterior / 2).tan() ** 2
    a = fmpq(2, 5)
    tan_half_area = arb.sin_pi_fmpq(a) * z / (1 + arb.cos_pi_fmpq(a) * z)
    triangle_area = 2 * tan_half_area.atan()
    polygon_area = pi / 15
    assert triangle_area > polygon_area
    return {
        "degree_five_corner_type": [5, 3, 3, 3, 3],
        "smallest_exterior_fold_degrees_approx": float(180 * exterior / pi),
        "normal_triangle_area_lower_bound_steradians_approx": float(triangle_area),
        "normal_pentagon_area_steradians_approx": float(polygon_area),
        "belts_with_a_degree_five_corner": 0,
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
