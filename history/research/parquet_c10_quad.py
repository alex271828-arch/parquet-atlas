"""Outer-panel certificates for every unanchored C10 monomer belt.

M is (3,4,3); D is the two-corner block (3,3,4),(4,3,3).
The accompanying proof gives the monotone bounds on their complete domains.
"""
from collections import Counter
from itertools import combinations_with_replacement, product

from flint import ctx

from parquet_gj_angle_checks import angle, c, s
from parquet_f_cap_witnesses import scale, sub
from parquet_hendecagon_outer import triangle_ray
from parquet_layer_links import dot
from parquet_mixed_chains import REAL, quad_step
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT

M, D = (3, 4, 3), (3, 3, 4)
LABELS = (3, 4, 5, 6, 8, 10)


def angular_sums(budget):
    return {sum(map(angle, fan)) for degree in range(1, 4)
            for fan in combinations_with_replacement(LABELS, degree)
            if sum(map(angle, fan)) < budget}


def hinge(fan, x):
    """Cosine of the ascending hinge on the 3-side of an M or D end."""
    a,b,k = fan
    y, _ = quad_step(10,fan,(x,(1-x*x).sqrt()),True)
    return (c(10)*c(k)+s(10)*s(k)*y-c(a)*c(b))/(s(a)*s(b))


def left_domain(fan):
    a,b,k = fan
    lo = (c(b)*c(k)-s(b)*s(k)-c(10)*c(a))/(s(10)*s(a))
    hi = (c(k)-c(10)*(c(a)*c(b)-s(a)*s(b))) / (s(10)*(s(a)*c(b)+c(a)*s(b)))
    # For a quadrilateral the two other directed strict determinant
    # inequalities can impose further bounds; only the enclosure is used.
    return lo, hi


def all_dimer_middle():
    """Eliminate a middle trapezoid, including its isolated pentagonal apex."""
    half, ss = REAL(1)/2, s(3)
    lower, upper = [(s(10)*y-half**2)/ss**2 for y in left_domain(D[::-1])]
    assert lower==-1 and REAL.lt(upper,-ss)
    assert REAL.lt(half**2+ss**2*upper,c(5))  # Z side and 6 middle angle
    # At a triangular edge-panel apex, two 6's leave less than 60
    # degrees. Their rays do not coincide, since |g| > sin(60 degrees).
    assert REAL.gt(-half/2-ss**3*upper,0)
    mixed_squared_chord = ss**2+REAL(9)/4*upper**2
    assert REAL.gt(mixed_squared_chord,2)
    g = -((5-8*c(5))/9).sqrt()
    assert ss**2+REAL(9)/4*g*g==2-2*c(5) and REAL.lt(lower,g) and REAL.lt(g,upper)
    y=(ss**2*g+half**2)/s(10)
    x=quad_step(10,D[::-1],(y,(1-y*y).sqrt()),True)[0]
    assert hinge(D,x)==g
    # B=(0,0,0) is the triangle's left bottom vertex and (1,0,0)
    # its right one. L is the top of the neighboring rectangle at B.
    H=(half,ss*x,ss*(1-x*x).sqrt())
    L=(s(10)*y,-c(10)*y,(1-y*y).sqrt())
    rectangle_upper=(c(10),s(10),REAL(0))
    z=(-L[0],L[1],L[2])
    along=sub(L,H)
    assert dot(L,H)==half and dot(along,z)==c(5)
    p=sub(z,scale(along,2*c(5)))
    assert all(dot(v,v)==1 for v in (z,along,p,rectangle_upper))
    residual=dot(p,rectangle_upper)
    assert REAL.gt(residual,-REAL(167)/1000) and REAL.lt(residual,-REAL(166)/1000)
    assert [k for k in LABELS if angle(k)<2-angle(4)-angle(3)-angle(5)]==[3,4]
    gamma_upper_cos=(3*upper-1)/4
    # The upper face across the short edge of a Z must be a pentagon.
    assert REAL.lt(gamma_upper_cos,-ss)
    assert max(angular_sums(1))==angle(30)
    assert REAL.gt(2*(c(5)-gamma_upper_cos),1)
    assert REAL.lt(gamma_upper_cos-c(5),c(6))
    assert max(angular_sums(2-angle(6)-angle(5)))==angle(6)
    return dict(rectangle_corner_labels=[3],middle_faces=['triangle'],
                isolated_mixed_gap_label=5,far_pentagon_gap_cosine_interval=[-0.167,-0.166],
                forced_face_across_short_edge_of_each_basal_Z='pentagon')


def check():
    half = REAL(1)/2
    ss = s(3)
    e = half-(1-c(10)).sqrt()
    fixed = (e-c(10)*half)/(s(10)*ss)
    pair = fixed,(1-fixed*fixed).sqrt()
    assert quad_step(10,M,pair,True)==pair
    d_next=quad_step(10,D,pair,True)
    assert d_next and quad_step(10,D[::-1],d_next,True)==pair
    g, d = hinge(M,fixed), hinge(D,fixed)
    assert g==e/ss and REAL.lt(g,0) and REAL.lt(d,0)
    u_cos, v_cos = -g,-d
    u_sin, v_sin = (1-g*g).sqrt(),(1-d*d).sqrt()
    # Bounds on the far gap cosine at the lower-angle end of an M.
    assert REAL.lt(ss*g,c(10))                             # trapezoid
    assert REAL.lt(1-2*ss*ss*g*g,c(5))                     # triangle MM
    assert REAL.lt(ss/2*(1-v_cos)+ss*u_sin*v_sin,half)    # triangle MD6
    md = -ss/2*u_cos*(1+v_cos)+ss*u_sin*v_sin             # triangle MD3
    assert md==c(10)
    for label, value in ((3,md), (6,ss/2*u_cos*(1-v_cos)+ss*u_sin*v_sin)):
        assert value==dot(triangle_ray(4,g,1,True),triangle_ray(label,d,-1,True))
    assert max(angular_sums(2-angle(3)-2*angle(4)))==angle(5)
    assert max(angular_sums(2-angle(3)-angle(4)-angle(6)))==angle(3)
    assert max(angular_sums(2-angle(4)-angle(6)))==angle(10)
    assert max(angular_sums(2-2*angle(3)-angle(4)))==angle(10)
    assert angle(4)+2*angle(10)>2
    lo,hi=left_domain(D)
    assert c(10)*half+s(10)*ss*lo==-ss                # cos(150 degrees)
    assert c(10)*half+s(10)*ss*hi==c(10)               # cos(144 degrees)
    by_dimer_count=Counter()
    for word in product((0,1),repeat=10):
        if any(word[i] and word[(i+1)%10] for i in range(10)):
            continue
        orbit={w[i:]+w[:i] for w in (word,word[::-1]) for i in range(10)}
        if word==min(orbit):
            by_dimer_count[sum(word)]+=1
    controls={}
    for ident, name, faces, _ in references():
        if ident not in ('J24','J25'): continue
        base, = (f for f in faces if len(f)==10)
        assert sorted({len(f) for f in faces}) in ([3,4,5,10],[3,5,10])
        assert all(sorted(len(f) for f in faces if v in f and f!=base)==[3]*3 for v in base)
        controls[ident]=name
    assert controls.keys()=={'J24','J25'}
    return dict(ten_cycle_matching_orbits=dict(sorted(by_dimer_count.items())),
                pure_monomer_dimer_belts=sum(by_dimer_count.values()),
                excluded_with_a_monomer=sum(n for k,n in by_dimer_count.items() if k<5),
                pure_dimer_belt_count=by_dimer_count[5],
                all_triangle_fan_nonfamily_witnesses=controls,
                rectangle_upper_gap_degrees='(144,150)',
                symmetric_MD3_required_upper_angle=144,
                all_dimer_middle=all_dimer_middle())


if __name__=='__main__':
    with ctx.workprec(160):
        report=check()
    save(OUT/'parquet-c10-quad.json',report)
    print(report)
