"""Classify PP hulls of two parallel polygon sites when at least one is a pentagon.

A horizontal support direction exposes a vertex or an edge in each cap. The
lateral facet over this direction occurs when at least one cap exposes an
edge. It is the convex hull of the two exposed sets, so it is a triangle
if one cap exposes an edge and a quadrilateral if both do. The face is
exposed in 3D by choosing the vertical slope to tie the two support values.

Two pentagons. If the cap normals do not coincide they interleave, giving
a connected belt of ten equilateral triangles and one antiprism type. If they
coincide then the belt has five quadrilaterals. Let t_i be the horizontal unit
direction of corresponding oriented cap edges and w_i the upward unit edge
between corresponding cap vertices. Write p_i=2<w_i,t_(i-1)> and
q_i=2<w_i,t_i>. Both are -1, 0 or 1 by the allowed quadrilateral angles.
Let c=cos(72°) and g(p,q)=(p-cq)/sqrt(4(1-c²)-p²-q²+2cpq). With t_i
pointing right and the connector traversing fixed height h, the displacement
of its top perpendicular to t_i, divided by h, is -g(p_i,q_i). At the other
end of the same lateral face it is g(q_(i+1),p_(i+1)). The two are equal.
Injectivity and oddness of g on the nine states force the successor to be
(-q_i,-p_i). After an odd cycle p_i=-q_i, with one constant state. The zero
case is a prism, and the two nonzero cases give uniform trapezoids exchanged
by interchanging the caps. Examples of all three types are checked below.

One pentagon and one rectangle. Their outward edge normal directions share
at most one ray, because the spacings are 72° and 90°. With zero shared
rays the nine lateral triangles form a connected belt; with one shared ray
the seven triangles form a connected chain. Equilaterality makes every
nonshared cap side unit after scaling. If there is a shared ray, planar
closure forces the one remaining side of each cap to be unit as well. Thus
the bases are a regular unit pentagon and a unit square in either case.

With zero shared rays two pentagon edge triangles have the same square
vertex as apex by pigeonhole, and the perpendicular bisectors of the two
edges place its projection at the pentagon center O. Some other square
vertex is also an apex, since one square vertex has normal cone width 90°.
Its projection has the same distances to the two endpoints of its pentagon
edge as O, since all crossing edge lengths and the vertical height agree.
It must be the reflection of O across that edge and at distance cot(36°)
from O. The only available square-vertex distances from O are 1 and sqrt(2).

With one shared ray, place it on the positive x axis. The other four
pentagon normals occur at 72°, 144°, 216°, 288° and expose four different
square corners. Each corner projects onto its corresponding pentagon edge's
perpendicular bisector, the radial line at the same angle. The square has
axis-aligned sides. The corners on the 72° and 288° lines have the same x,
hence have y=+1/2,-1/2 by unit side length and order. Its width would be
(cot(72°)+cot(36°))/2=1/(2 sin(36°))<1, an impossibility. Hence the mixed
sector is empty. All numerical comparisons below use exact real algebraic
arithmetic; the hulls are recovered independently of this proof.
"""
from itertools import product

import z3

from parquet_decode_host import fingerprint, polygon_kind, project_code
from parquet_host_geometry import _simple, _true
from parquet_parallel_rectangle_hulls import hull


C72 = _simple((z3.Sqrt(5)-1)/4)
S72 = _simple(z3.Sqrt(1-C72*C72))
C36 = _simple((1+z3.Sqrt(5))/4)
S36 = _simple(z3.Sqrt(1-C36*C36))


def verify_local_tests():
    states = list(product((-1,0,1),repeat=2))
    slope = {}
    for p,q in states:
        divisor_squared = _simple(4*(1-C72*C72)-p*p-q*q+2*C72*p*q)
        assert _true(divisor_squared>0)
        slope[p,q] = _simple((p-C72*q)/z3.Sqrt(divisor_squared))
    for p,q in states:
        successors = [(r,s) for r,s in states if _true(slope[p,q]==-slope[s,r])]
        assert successors == [(-q,-p)]
    cross_distance = _simple(C36/S36)
    assert _true(cross_distance>1) and _true(cross_distance<z3.Sqrt(2))
    width = _simple((C72/S72+C36/S36)/2)
    assert _true(width==1/(2*S36)) and _true(width<1)


def pentagon(radius,height=0,twist=False):
    x,y = (C36,S36) if twist else (1,0)
    points = []
    for _ in range(5):
        points.append((_simple(radius*x),_simple(radius*y),_simple(height)))
        x,y = _simple(C72*x-S72*y), _simple(S72*x+C72*y)
    return points


def examples():
    radius = _simple(1/(2*S36))
    bottom = pentagon(radius)
    yield "prism", bottom + pentagon(radius,1)
    # Apothem difference one. A side face has in-plane altitude sqrt(3)tan36.
    frustum_height = _simple(z3.Sqrt(3*(S36/C36)**2-1))
    yield "frustum", pentagon(2/C36) + pentagon(1/C36,frustum_height)
    horizontal_squared = _simple(2*radius*radius*(1-C36))
    antiprism_height = _simple(z3.Sqrt(1-horizontal_squared))
    yield "antiprism", bottom + pentagon(radius,antiprism_height,twist=True)


if __name__ == "__main__":
    verify_local_tests()
    print("Mixed rectangle and pentagon: 0 types.")
    distinct = set()
    for name,points in examples():
        faces = hull(dict(enumerate(points)))
        uid = fingerprint(project_code(faces))
        inventory = sorted(polygon_kind(angles) for _,angles in faces)
        print(f"Pentagonal {name}: {''.join(inventory)} {uid}")
        distinct.add(uid)
    assert len(distinct)==3
