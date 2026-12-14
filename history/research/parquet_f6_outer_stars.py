"""Certificate excluding one-layer extensions of the six-quadrivalent F6 belt.

Test the face E across v3-v4, with indices 0,...,8 starting at the unique 5.
An equilateral triangle or a 60-120 trapezoid are the only words for E.
For each possibility a known open vertex link at an outer vertex cannot close.
All spherical comparisons use outward-rounded Arb interval arithmetic.

Run using Python 3.10 and python-flint 0.9.
"""

import json
from itertools import combinations_with_replacement, product

from flint import arb, ctx, fmpq

from parquet_mixed_chains import chain_fold
from parquet_trivalent_ring import ANGLE, DEN, FACE, trig_ball
from parquet_trivalent_survey import FACES, NEIGHBORS


START = 1
# The trivalent anchor v1 and the three following stars in the certified F6 belt.
PATH = ((4, 4), (4, 3, 3), (3, 4, 3), (3, 3, 3))


def spoke_cosine(i, right):
    """Cosine of the interior dihedral at an off-base edge at corner i.

    At the quadrivalent corner let u,v be the rays bounding F, w,z the
    outside rays beside u,v respectively. The right spoke has ray z and
    bisects the known link chain v,z,w. The left spoke w bisects u,w,z.
    """
    left, middle, last = PATH[i - START]
    cf, sf = trig_ball(FACE[i])
    cl, sl = trig_ball(left)
    cm, sm = trig_ball(middle)
    cr, sr = trig_ball(last)
    if right:
        x, _ = chain_fold(START, PATH[:i-START], False)
        dot_vw = cf*cl + sf*sl*x
        return (dot_vw - cr*cm) / (sr*sm)
    x, _ = chain_fold(START, PATH[:i+1-START], False)
    dot_uz = cf*cr + sf*sr*x
    return (dot_uz - cl*cm) / (sl*sm)


def three_sector_cosine(left, right, dx, dy):
    # Three known sectors (left,3,right); dx,dy are the dihedral cosines
    # adjoining the middle sector. Use its plane as the coordinate plane.
    cl, sl = trig_ball(left)
    cb, sb = trig_ball(3)
    cr, sr = trig_ball(right)
    sx = (1-dx*dx).sqrt()
    sy = (1-dy*dy).sqrt()
    return (cl*cb*cr + sb*(cl*sr*dy + sl*cr*dx)
            + sl*sr*(sx*sy - cb*dx*dy))


def largest_remaining_sum(labels):
    """Greatest total length of a missing chain allowed by positive defect."""
    # The known angles consume at least 210 degrees. Any missing angle
    # must be strictly below 150 degrees, so its regular label is at most 11.
    used = sum(ANGLE[n] for n in labels)
    assert 6 * used >= 7 * DEN
    maximum = 0
    for count in (1, 2):  # three additional angles would contribute at least 180 degrees
        for rest in combinations_with_replacement(range(3, 12), count):
            total = sum(ANGLE[n] for n in rest)
            if used + total >= 2*DEN:
                continue
            maximum = max(maximum, total)
    return maximum


def certificate():
    ctx.prec = 192
    mixed = {w for w in FACES if any(x == y == 3 for x,y in zip(w, w[1:]+w[:1]))}
    assert mixed == {(3,3,6,6)}
    # A single equiangular face containing angle label 3 is a triangle.
    left = sorted(NEIGHBORS[4])
    right = sorted(NEIGHBORS[3])
    assert left == [4,12] and right == [3,6,12,30]
    dx = spoke_cosine(3, True)
    dy = spoke_cosine(4, False)
    cases = []

    def check(shape, labels, cosine):
        maximum = largest_remaining_sum(labels)
        # The end-ray distance must be at most the sum of the missing sectors.
        # All tested lengths are below pi, where cosine is strictly decreasing.
        if not cosine < arb.cos_pi_fmpq(fmpq(maximum, DEN)):
            raise ArithmeticError(("Unexcluded upper vertex", shape, labels))
        cases.append({
            "face_on_v3_v4": shape,
            "known_outer_sectors": labels,
            "end_ray_distance_deg_approx": float(cosine.acos()*180/arb.pi()),
            "upper_bound_on_remaining_sector_sum_deg": float(
                fmpq(2*DEN-sum(ANGLE[n] for n in labels), DEN)*180),
            "greatest_remaining_sector_sum_deg": float(fmpq(maximum,DEN)*180),
            "possible_completions": [],
        })

    for a in left:
        ca, sa = trig_ball(a)
        ct, st = trig_ball(6)
        check("trapezoid", [a,6], ca*ct + sa*st*dx)
    for a,b in product(left,right):
        check("triangle", [a,3,b], three_sector_cosine(a,b,dx,dy))
    return {
        "marked_face": FACE,
        "tested_edge": [3,4],
        "spoke_interior_dihedrals_deg_approx": [float(x.acos()*180/arb.pi()) for x in (dx,dy)],
        "outer_vertex_cases": cases,
        "one_layer_extension_types": [],
    }


if __name__ == "__main__":
    print(json.dumps(certificate(), indent=2))
