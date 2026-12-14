"""Exact far-end constraints for an edge between the two 120-degree corners.

x is the cosine of the dihedral on a 120--150 seed edge. At the two ends
of the 120--120 seed edge the cosines on its off-seed spokes are equal.
The 5,5 belt has a pentagon on either side of this edge panel.
"""
from parquet_hp_window import quad_domain
from parquet_layer_links import outer_link
from parquet_mixed_chains import REAL, tri_cos, trig


def seed_domain():
    lo12, hi12 = quad_domain(12, (3,3,3))
    lo6, hi6 = quad_domain(6, (3,5,3))
    assert REAL.gt(lo12, lo6) and REAL.lt(hi6, hi12)
    return lo12, hi6


def central_spoke(x):
    cf, sf = trig(6, True)
    c, s = trig(3, True)
    cp, sp = trig(5, True)
    return (cf*c + sf*s*x - c*cp)/(s*sp)


def triangle_root():
    return (2-REAL(5).sqrt())/3


def certify():
    lo, hi = seed_domain()
    x0 = triangle_root()
    assert REAL.lt(lo,x0) and REAL.lt(x0,hi)
    d0 = tri_cos(5,3,5,True)
    assert central_spoke(x0) == d0
    dl, dh = central_spoke(lo), central_spoke(hi)
    c, _ = trig(3,True)
    p, s = trig(5,True)
    # The symmetric (5,3,5) chain has endpoint dot product
    # 1 - sin(108)^2 (1+cos(60)) (d-d0)^2, by the spherical cosine law.
    # It reaches 1 at d0. Its minimum on the interval is at an endpoint.
    assert all(REAL.gt(1-s*s*(1+c)*(d-d0)**2, c) for d in (dl,dh))
    # The angle budget is 84 degrees. Only a single 60-degree sector or
    # coincident end rays can complete the chain. The first is too long.
    assert outer_link((5,3,5), (d0,d0))

    # A trapezoid produces two (5,6) spoke ends. At either end the only
    # two-sector completion in the 132-degree budget is (3,3); its strict
    # admissible domain contains the entire actual range of d.
    ql, qh = quad_domain(5,(6,3,3))
    assert REAL.lt(ql,dl) and REAL.lt(dh,qh)
    f, sf = trig(6,True)
    g = lambda d: p*f + s*sf*d
    assert REAL.lt(g(dh),c) and REAL.gt(g(dl),p) and g(d0) == 0
    # A one-sector completion is possible only for a 90-degree gap.
    return {'triangle_only_x': repr(x0), 'triangle_tip_sectors': (5,3,5),
            'trapezoid_two_sector_completion': (3,3),
            'trapezoid_single_sector_label_at_triangle_root': 4}


if __name__ == '__main__':
    print(certify())
