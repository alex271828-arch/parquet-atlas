"""Outer spherical-link certificate for the (5,5) belt on (6,12^10).

Run with Python 3.10 and python-flint. The angular obstruction uses only a
single pentagon and therefore holds for all positive lengths of its sides.
"""

import json
from itertools import product

from flint import arb, ctx

from parquet_f_cap_witnesses import add, cross, dot, scale
from parquet_hp_outer import ball, can_span, neighbors, words
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_trivalent_ring import ANGLE, DEN, trig_ball


def apex_rays(a, b, fold):
    """The two pentagon rays u,v and the flanking rays w,z, all based at its apex."""
    c, s = trig_ball(5)
    ca, sa = trig_ball(a)
    cb, sb = trig_ball(b)
    y = (1-fold*fold).sqrt()
    u, v = (arb(1), arb(0), arb(0)), (c, s, arb(0))
    w = (ca, sa*fold, sa*y)
    z = (c*cb+s*sb*fold, s*cb-c*sb*fold, sb*y)
    return u, v, w, z


def det(u, v, w):
    return dot(u, cross(v, w))


def certify(endpoint_pairs=((12,12), (6,12), (12,6))):
    """Check apices of pentagons flanked by the indicated upper spoke sectors.

    A 6 comes from a (5,5) spoke on a 120-degree seed corner, and a 12
    from a (4,5) spoke on a 150-degree corner (in either order).
    """
    ctx.prec = 192
    if not endpoint_pairs or any(a not in (6,12) or b not in (6,12) for a,b in endpoint_pairs):
        raise ValueError("The spoke-end argument requires endpoint labels 6 or 12.")

    # The two sectors beside the far end of a spoke are the same angles
    # as at its basal end, and the dihedral is constant along the spoke.
    # Thus their end-ray distance equals the original seed corner. Every
    # sector is >=60 degrees. The budget is at most 162, so there cannot
    # be three new sectors, and a pair can only use labels 3 or 4.
    for f, (a, b) in ((12, (4, 5)), (6, (5, 5))):
        x = tri_cos(a, b, f, True)
        ca, sa = trig(a, True)
        cb, sb = trig(b, True)
        assert ca*cb + sa*sb*x == trig(f, True)[0]
        budget = 2*DEN-ANGLE[a]-ANGLE[b]
        assert budget < ANGLE[3]+ANGLE[5] and budget <= 3*ANGLE[3]
        assert not any(ANGLE[f] < ANGLE[i]+ANGLE[j] < budget
                       for i,j in product((3,4), repeat=2))
    # A two-sector chain attaining equality in the spherical triangle
    # inequality would make its two facets coplanar. Only one remains.

    # Each of the two roof edges of a pentagon now adjoins a known
    # trihedral spoke endpoint. The pentagon/upper facet dihedral is
    # the same regardless of which end of the eleven-gon it comes from.
    fold = tri_cos(5, 12, 4, True)
    assert fold == tri_cos(5, 6, 5, True)
    x = ball(fold)
    ordinary_apex_gaps = []
    for left, right in endpoint_pairs:
        possible = []
        for a, b in product(sorted(neighbors(left)), sorted(neighbors(right))):
            _, _, w, z = apex_rays(a, b, x)
            gap = dot(w,z)
            if (left, right) == (12,12) and a <= b and ANGLE[a]+ANGLE[5]+ANGLE[b] < 2*DEN:
                degrees = gap.acos()*180/arb.pi()
                lower = int(float(degrees))
                assert lower < degrees < lower+1
                ordinary_apex_gaps.append({'labels': [a,b], 'gap_degrees': [lower,lower+1]})
            if can_span((a,5,b), gap):
                possible.append((a,b))
        assert possible == [(3,3)]
    # The two boundary rays at the only surviving apex angle choice
    # subtend between 87 and 88 degrees. A single permitted face cannot
    # span that gap and the deficit budget allows only two 60s as a pair.
    u, v, w, z = apex_rays(3, 3, x)
    gap_cos = dot(w, z)
    gap_degrees = gap_cos.acos()*180/arb.pi()
    assert 87 < gap_degrees < 88
    budget = 2*DEN-2*ANGLE[3]-ANGLE[5]
    assert 2*ANGLE[3] < budget < ANGLE[3]+ANGLE[4]
    # For reference, the exposed facets at the intervening 12--12 rim
    # edges or single 6 corner also have their words entirely fixed.
    rectangular_rim_faces = [f for f in words(12,12) if f[2] == f[-1] == 3]
    exceptional_rim_faces = [f for f in words(6,3) if f[-1] == 3]
    assert rectangular_rim_faces == [(12,12,3,12,12,3)]
    assert exceptional_rim_faces == [(6,3,6,3)]

    # In a convex link with cyclic rays (u,v,z,k,w), the diagonal wz
    # splits the angle at w into alpha=uwz and beta=zwk. Writing G=w.z
    # and U=u.z, the two cosines have the same positive denominator
    # sin(60)*sqrt(1-G^2) and numerators U-G/2 and (1-G)/2.
    c3, s3 = trig(3, True)
    c5, s5 = trig(5, True)
    exact_uz = c5*c3 + s5*s3*fold
    exact_gap = c5*c3*c3 + 2*s5*c3*s3*fold + s3*s3*(1-(1+c5)*fold*fold)
    root_five = REAL(5).sqrt()
    assert exact_uz == (1-root_five)/2 and exact_gap == (5*root_five-11)/4
    numerator = exact_uz + c3 - exact_gap
    assert numerator == (15-7*root_five)/4 and REAL.lt(numerator, 0)
    # Hence cos(alpha) < -cos(beta), so alpha+beta > pi.
    denominator = trig_ball(3)[1]*(1-gap_cos*gap_cos).sqrt()
    alpha = ((dot(u,z)-gap_cos/2)/denominator).acos()*180/arb.pi()
    beta = (((1-gap_cos)/2)/denominator).acos()*180/arb.pi()
    assert 137 < alpha < 138 and 56 < beta < 57 and 194 < alpha+beta < 195

    # Independent orientation check. If k were the ray between the final
    # sectors, it would be a unit ray with dot(k,w)=dot(k,z)=1/2.
    # The sphere intersects these two planes at exactly two points.
    # The cyclic link order is u,v,z,k,w. Every consecutive triple
    # must have the same orientation at a strictly convex vertex.
    midpoint = scale(add(w,z), 1/(2*(1+gap_cos)))
    normal = cross(w,z)
    offset = scale(normal, ((1-dot(midpoint,midpoint))/dot(normal,normal)).sqrt())
    k_plus, k_minus = add(midpoint,offset), add(midpoint,scale(offset,-1))
    fixed_turn = det(u,v,z)
    plus_turn = det(v,z,k_plus)
    minus_turn = det(z,k_minus,w)
    assert fixed_turn > 0 and plus_turn < 0 and minus_turn < 0
    return {
        "far_spoke_end_missing_sectors": {"ordinary": [12], "exceptional": [6]},
        "pentagon_apex_flanking_angles": [3,3],
        "ordinary_apex_gaps": ordinary_apex_gaps,
        "upper_word_on_rectangle": rectangular_rim_faces[0],
        "upper_word_at_exceptional_spoke_end": exceptional_rim_faces[0],
        "pentagon_apex_gap_in_degrees": [87,88],
        "pentagon_apex_required_new_sectors": [3,3],
        "link_angle_at_w_in_degrees": {
            "first_part": [137, 138], "second_part": [56, 57], "sum": [194, 195],
            "sum_of_cosines_numerator": "(15-7*sqrt(5))/4",
        },
        "oriented_determinants_approx": {"fixed_u_v_z": float(fixed_turn),
                                        "positive_root_v_z_k": float(plus_turn),
                                        "negative_root_z_k_w": float(minus_turn)},
        "strictly_convex_completions_of_pentagon_apex": 0,
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
