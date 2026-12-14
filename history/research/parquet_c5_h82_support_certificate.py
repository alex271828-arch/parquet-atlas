"""Certify strict supporting planes for every length-feasible bare H82 layer.

The reference layer has a regular unit pentagon and fifteen equilateral
triangles. A wedge rhombus may extend one triangle to a parallelogram. A
trapezoid degenerates to its reference triangle when its short base vanishes.
For any feasible assignment interpolate its basal-edge and spoke lengths
from 1 to a feasible vector. Every strict long-base comparison holds for
positive interpolation parameter. The face planes have fixed normals, with
positions determined by the basal vertices. For sufficiently small positive
parameter the finitely many strict support inequalities below persist.

At a reference vertex where several split vertices coincide, each separation
is a sum of positive short-base lengths times the directions checked below.
At an edge-panel apex the short base joins the left and right spoke tips.
There can be one further short edge at either tip, from a wedge. At a
middle-spoke tip at most two wedge short edges can appear. This exhausts
the coincident vertices. The checks apply to the disk before outer gluings.
"""
from flint import arb, ctx

from parquet_c5_h82_direction_certificate import middle_ray
from parquet_f_cap_witnesses import add, cross, dot, scale, sub


def certify():
    zero, one = arb(0), arb(1)
    origin = (zero, zero, zero)
    sine60 = arb(3).sqrt()/2
    cosine72 = (arb(5).sqrt()-1)/4
    sine72 = (1-cosine72*cosine72).sqrt()
    x, y = one, zero
    roots, tangents, first, last = [], [], [], []
    point = origin
    for _ in range(5):
        roots.append(point)
        tangent = x, y, zero
        transverse = (9*y/10, -9*x/10, -arb(19).sqrt()/10)
        tangents.append(tangent)
        first.append(add(scale(tangent, one/2), scale(transverse, sine60)))
        last.append(sub(scale(transverse, sine60), scale(tangent, one/2)))
        point = add(point, tangent)
        x, y = cosine72*x-sine72*y, sine72*x+cosine72*y
    # Changing the unit side lengths to the feasible basal lengths still
    # closes this pentagon, by its two intrinsic vector-closure equations.
    middle = [middle_ray(last[i-1], first[i]) for i in range(5)]
    points = roots + [add(roots[i], first[i]) for i in range(5)] + [
        add(roots[i], middle[i]) for i in range(5)]
    # Root face, then edge panel, outgoing wedge and incoming wedge at each
    # root. Zero through four denote roots, five through nine panel apices,
    # and ten through fourteen middle-spoke tips.
    faces = [tuple(range(5))]
    edge, outgoing, incoming = [], [], []
    for i in range(5):
        j, h = (i+1) % 5, (i-1) % 5
        edge.append(len(faces))
        faces.append((j, i, 5+i))
        outgoing.append(len(faces))
        faces.append((i, 10+i, 5+i))
        incoming.append(len(faces))
        faces.append((i, 5+h, 10+i))

    normals = []
    base_tests = 0
    for face in faces:
        a, b, c = [points[v] for v in face[:3]]
        normal = cross(sub(b, a), sub(c, a))
        outside = [dot(normal, sub(p, a)) for j, p in enumerate(points) if j not in face]
        if outside[0] > 0:
            normal = scale(normal, -1)
            outside = [-value for value in outside]
        assert all(value < 0 for value in outside)
        base_tests += len(outside)
        normals.append(normal)

    rhombus_tests = 0
    for i in range(5):
        for f, ray in ((incoming[i], last[i-1]), (outgoing[i], first[i])):
            extra = add(roots[i], add(ray, middle[i]))
            for k, face in enumerate(faces):
                if k != f:
                    assert dot(normals[k], sub(extra, points[face[0]])) < 0
                    rhombus_tests += 1

    split_tests = 0
    for i in range(5):
        j = (i+1) % 5
        # A Z wedge whose short edge starts at a spoke tip advances in the
        # direction of that wedge's other spoke, parallel to its long base.
        pairs = [
            (outgoing[i], last[i-1]), (incoming[i], first[i]),  # middle tip
            (outgoing[i], tangents[i]), (outgoing[i], middle[j]),
            (edge[i], middle[i]), (edge[i], middle[j]),
            (incoming[j], scale(tangents[i], -1)), (incoming[j], middle[i]),
        ]
        for plane, ray in pairs:
            assert dot(normals[plane], ray) < 0
            split_tests += 1
    return base_tests, rhombus_tests, split_tests


if __name__ == '__main__':
    with ctx.workprec(160):
        base, rhombi, splits = certify()
    print(f'certified strict support: {base} reference incidences, '
          f'{rhombi} potential rhombus incidences, {splits} split directions')
