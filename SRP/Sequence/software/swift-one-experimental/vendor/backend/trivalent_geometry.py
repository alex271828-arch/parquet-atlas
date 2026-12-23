"""Admissibility of an exact, completely reconstructed panel sphere."""
from fractions import Fraction
from itertools import combinations
from math import floor
from time import monotonic

from flint import arb, ctx
from general_routes import exact_modules, fixed_geometry
from trivalent_metric import A, chord, cosine, cross, dot, sub


def coordinate_boxes(points):
    """Use floats only to propose dyadic bounds; verify both inequalities exactly."""
    scale = 1 << 40
    bounds, boxes, cache = {}, {}, {}
    for v, point in points.items():
        bounds[v], boxes[v] = [], []
        for x in point:
            key = x.text()
            if key not in cache:
                middle = floor(float(x)*scale)
                lo, hi = middle-2, middle+2
                if ((x - A(Fraction(lo,scale))).sign() < 0 or
                        (A(Fraction(hi,scale)) - x).sign() < 0):
                    return None
                cache[key] = ([lo,hi], arb(lo).union(arb(hi))/scale)
            bound, box = cache[key]
            bounds[v].append(bound)
            boxes[v].append(box)
    return scale,bounds,boxes


def strict_support(faces,points):
    """Positive certificate only. Coplanarity or a failed side test passes to general geometry."""
    with ctx.workprec(160):
        data = coordinate_boxes(points)
        if data is None:
            return None
        scale,bounds,boxes = data
        orientation = None
        normals = []
        tested = 0
        for face in faces:
            a,b,c = face[:3]
            n = cross(sub(points[b],points[a]),sub(points[c],points[a]))
            normals.append(n)
            bn = cross(sub(boxes[b],boxes[a]),sub(boxes[c],boxes[a]))
            outside = points.keys()-set(face)
            if not outside:
                return None
            for v in outside:
                tested += 1
                val = sum(x*y for x,y in zip(bn,sub(boxes[a],boxes[v])))
                sign = 1 if val>0 else -1 if val<0 else dot(n,sub(points[a],points[v])).sign()
                if not sign or (orientation is not None and sign != orientation):
                    return None
                orientation = sign

    # Positive off-face inequalities show that the face is exactly a facet
    # of the vertex hull. The input sphere crosses each edge into its other
    # facet, so facet adjacency covers the entire hull boundary.
    center = [sum(row[j] for row in points.values())/len(points) for j in range(3)]
    margins = [dot(n,sub(points[f[0]],center))*orientation for n,f in zip(normals,faces)]
    if not all(m.sign()>0 for m in margins):
        raise ArithmeticError('Barycenter inconsistent with strict facet planes')
    # Twice a unit regular n-gon's area divided by |first-corner cross product|.
    factors = {n:A(n)/(2*(1-cosine(2,n))) for n in {len(f) for f in faces}}
    volume = sum(m*factors[len(f)] for f,m in zip(faces,margins))
    return dict(method='strict supporting facets of the exact vertex hull',
                proper_embedding=True,kernel_kind='strict_feasible',all_vertices_exposed=True,
                oriented_faces=faces if orientation==1 else [f[::-1] for f in faces],
                coordinate_scale=scale,coordinate_bounds=bounds,off_face_tests=tested,
                visibility_center=[x.text() for x in center],face_margins=[x.text() for x in margins],
                signed_volume_times_six=volume.text())



def strict_radial(faces,points):
    """Test the strict-kernel/radial-winding theorem on directly verified enclosures."""
    from island_growth import radial_backend
    with ctx.workprec(160):
        data = coordinate_boxes(points)
        if data is None:
            return None
        scale,bounds,boxes = data
        cert = radial_backend().certify_geometry(faces,boxes,require_exposed=False)
    if not cert['geometry_certified']:
        return None
    star = cert['strict_star']
    center = [A(Fraction(a,b)) for a,b in star['center_rational']]
    oriented = cert['oriented_faces']
    if star['orientation']<0:
        oriented = [face[::-1] for face in oriented]
    margins = []
    for face in oriented:
        a,b,c = (points[v] for v in face[:3])
        margins.append(dot(cross(sub(b,a),sub(c,a)),sub(a,center)))
    if not all(m.sign()>0 for m in margins):
        raise ArithmeticError('Radial certificate and exact inward face distances disagree')
    factors = {n:A(n)/(2*(1-cosine(2,n))) for n in {len(f) for f in faces}}
    volume = sum(m*factors[len(f)] for f,m in zip(oriented,margins))
    return dict(method='strict kernel and single-winding vertex links',
                proper_embedding=True,kernel_kind='strict_feasible',all_vertices_exposed=None,
                oriented_faces=oriented,coordinate_scale=scale,coordinate_bounds=bounds,
                radial_certificate=cert,visibility_center=[v.text() for v in center],
                face_margins=[m.text() for m in margins],signed_volume_times_six=volume.text())

def fixed_points(points):
    """Translate FLINT root indices to increasing real-root order for the existing backend."""
    from listed_metrics import scalar
    from fold_exact import algebraic_value
    z,_,_ = exact_modules()
    cache = {}
    for p in points.values():
        for value in p:
            text = value.text()
            if text in cache:
                continue
            coefficients,index = scalar(text)
            if len(coefficients)==2:
                cache[text] = z.RealVal(Fraction(-coefficients[0],coefficients[1]))
            else:
                terms = [f'(* {c} (^ x {i}))' for i,c in enumerate(coefficients) if c]
                cache[text] = algebraic_value(f'(root-obj (+ {" ".join(terms)}) {index})')
    return {v:[cache[x.text()] for x in p] for v,p in points.items()}


def classify_pose(faces,points,deadline=None):
    """Return the labeled body, a proved exclusion, or an explicit unresolved reason.

    Faces must already have been normalized as a connected oriented sphere.
    A full regular face is checked by its complete labeled chord table.
    """
    if set(points) != set().union(*map(set,faces)):
        return 'open',dict(reason='incomplete vertex placement')
    order = sorted(points)
    xyz = {v:[x.text() for x in points[v]] for v in order}
    seen = {}
    for v in order:
        key = tuple(xyz[v])
        if key in seen:
            return 'excluded',dict(reason='coincident vertices',labels=[seen[key],v])
        seen[key] = v

    # Square a coordinate difference once per distinct pair of scalars.
    squares, distances = {}, {}
    def distance(a,b):
        parts = []
        for i in range(3):
            key = tuple(sorted((xyz[a][i],xyz[b][i])))
            if key not in squares:
                d = points[a][i]-points[b][i]
                squares[key] = d*d
            parts.append(squares[key])
        key = tuple(sorted(x.text() for x in parts))
        if key not in distances:
            distances[key] = sum(parts).text()
        return distances[key]

    for f in faces:
        for i,j in combinations(range(len(f)),2):
            actual = distance(f[i],f[j])
            wanted = chord(len(f),j-i).text()
            if actual!=wanted:
                return 'excluded',dict(reason='incorrect regular face chord',face=f,
                                       pair=[f[i],f[j]],actual=actual,expected=wanted)
    if deadline is not None and monotonic()>=deadline:
        return 'open',dict(reason='allowance expired before embedding check')
    geometry = strict_support(faces,points)
    if geometry is None:
        geometry = strict_radial(faces,points)
    if geometry is None:
        # The complete inherited predicate tests face intersections and the
        # closed kernel, including possible centers on the kernel boundary.
        zpoints = fixed_points(points)
        verdict,geometry = fixed_geometry(faces,zpoints,deadline)
        if verdict!='admissible':
            return verdict,geometry
        geometry['proper_embedding'] = True
        # A boundary witness need not imply that the entire kernel is flat.
        z,_,g = exact_modules()
        from fold_exact import algebraic_value
        strict = all(g.positive(algebraic_value(x)) for x in geometry['face_margins'])
        geometry['kernel_kind'] = 'strict_feasible' if strict else 'closed_feasible'

    metric = [distance(a,b) for a,b in combinations(order,2)]
    return 'admissible',dict(vertex_order=order,coordinates_exact=[xyz[v] for v in order],
                             squared_distances_exact=metric,geometry=geometry)
