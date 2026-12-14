"""Completeness and independent convexity checks for the (6,6,12,12)^2 trivalent census."""

from flint import arb, ctx

from parquet_hp_outer import ball, neighbors
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_octagon_second_links import BELT as PENTAGON_BELT
from parquet_octagon_third_links import BELT as TRIANGLE_BELT, FACE
from parquet_trivalent_ring import stars
from parquet_trivalent_survey import FACES, exact_rings


def certify():
    ctx.prec = 192
    # Any label n>30 belongs only to an equiangular panel. Its marked edge
    # must join two 6s: at a 12, even a 12 together with a 3 gives zero
    # defect. At either 6 the other sector must then be 3. The next edge
    # joins this 6 to a 12 and must carry the same fold at both ends.
    assert max(max(word) for word in FACES) == 30
    assert neighbors(3) == {3, 6, 12, 30}
    twelve_end = [(a,b) for a,b in stars(12) if a in neighbors(3)]
    assert twelve_end == [(3,b) for b in range(5,12)] + [(6,3)]
    # C(6,3,n)=(1-4cos(2pi/n))/3 decreases with n.
    assert all(REAL.gt(tri_cos(12,a,b,True), tri_cos(6,3,30,True)) for a,b in twelve_end)
    assert exact_rings(FACE) == {((4,4),)*8, PENTAGON_BELT, TRIANGLE_BELT}

    # Choose a pentagon based on 6--6. Its plane and the two forced upper
    # support planes contain the feasible tangent cone in a trihedral cone.
    # Its symmetric spherical triangle has sides 108 degrees, beta, beta.
    # The cosine law gives cos(D) = tan(54 degrees)*cot(beta).
    fold = tri_cos(5,6,5,True)
    c, s = trig(5,True)
    cot_beta = fold*s/(1-c)
    cos_beta = cot_beta/(1+cot_beta*cot_beta).sqrt()
    beta = ball(cos_beta).acos()
    beta_degrees = beta*180/arb.pi()
    assert 112 < beta_degrees < 113 and neighbors(6) == {3,6,12,30}
    # Only 60-degree flanks fit between the known facets. Their free rays
    # are each at arc distance beta-60 degrees from the third cone ray.
    cos_gamma = (c-cos_beta**2)/(1-cos_beta**2)
    delta = beta-arb.pi()/3
    cos_gap = delta.cos()**2 + delta.sin()**2 * ball(cos_gamma)
    gap = cos_gap.acos()*180/arb.pi()
    assert 87 < gap < 88
    # A single sector cannot equal this gap. At least two yield link
    # perimeter >=348 degrees. In a hemisphere convex polygon perimeter
    # is monotone by inclusion: clipping by a great circle replaces a
    # removed boundary arc by the shorter joining geodesic segment.
    assert 108+2*beta_degrees < 348
    return {'trivalent_belts': 3, 'sufficient_seed_sector_label_bound': 30,
            'enclosing_perimeter_degrees': float(108+2*beta_degrees),
            'pentagon_apex_gap_degrees': float(gap)}


if __name__ == '__main__':
    print(certify())
