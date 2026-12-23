"""Certificates for geometry and local uniqueness of an already defined metric system.

A geometry certificate is conditional on an exact regular-panel metric pose in the
supplied coordinate balls. It never proves that such a pose exists. The uniqueness
certificate likewise proves at most one root, and applies only after rigid motions
have been removed. These distinctions prevent a square subsystem or a small
floating residual from silently becoming an existence claim.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations

import numpy as np
from flint import arb
from scipy.linalg import qr
from scipy.optimize import linprog


def dot(a, b):
    return sum((x*y for x, y in zip(a, b)), arb(0))


def sub(a, b):
    return [x-y for x, y in zip(a, b)]


def cross(a, b):
    return [a[(i+1) % 3]*b[(i+2) % 3]-a[(i+2) % 3]*b[(i+1) % 3]
            for i in range(3)]


def coherent_faces(cycles):
    """Validate and orient a connected closed spherical manifold."""
    faces = [list(face) for face in cycles]
    if not faces or any(len(f) < 3 or len(set(f)) != len(f) for f in faces):
        raise ValueError('Expected simple polygonal face cycles')
    labels = list(dict.fromkeys(v for f in faces for v in f))
    order = {v: i for i, v in enumerate(labels)}
    edges = defaultdict(list)
    links = defaultdict(lambda: defaultdict(list))
    for i, face in enumerate(faces):
        for j, b in enumerate(face):
            a, c = face[j-1], face[(j+1) % len(face)]
            edge = tuple(sorted((a, b), key=order.__getitem__))
            edges[edge].append((i, a == edge[0]))
            links[b][a].append(c)
            links[b][c].append(a)
    if any(len(row) != 2 for row in edges.values()) or len(labels)-len(edges)+len(faces) != 2:
        raise ValueError('Expected a closed spherical manifold')
    for link in links.values():
        if any(len(row) != 2 for row in link.values()):
            raise ValueError('Invalid vertex link')
        seen = set()
        todo = [next(iter(link))]
        while todo:
            vertex = todo.pop()
            if vertex not in seen:
                seen.add(vertex)
                todo.extend(link[vertex])
        if len(seen) != len(link):
            raise ValueError('Disconnected vertex link')
    adjacency = defaultdict(list)
    for (i, a), (j, b) in edges.values():
        adjacency[i].append((j, a == b))
        adjacency[j].append((i, a == b))
    flip = {0: False}
    todo = [0]
    while todo:
        i = todo.pop()
        for j, different in adjacency[i]:
            parity = flip[i] ^ different
            if j not in flip:
                flip[j] = parity
                todo.append(j)
            elif flip[j] != parity:
                raise ValueError('Nonorientable surface')
    if len(flip) != len(faces):
        raise ValueError('Disconnected surface')
    return [face[::-1] if flip[i] else face for i, face in enumerate(faces)]


def _dyadic(value):
    return list(float(value).as_integer_ratio())


def _strict_witness(rows):
    """Propose a separator numerically, then prove all inequalities with Arb."""
    if not rows or any(not x.is_finite() for row in rows for x in row):
        return None
    mid = np.array([[float(x.mid()) for x in row] for row in rows])
    if not np.isfinite(mid).all():
        return None
    dimension = mid.shape[1]
    scales = np.linalg.norm(mid, axis=1)
    if np.any(scales == 0):
        return None
    proposal = linprog([0.0]*dimension+[-1.0],
                       A_ub=np.column_stack((-mid/scales[:, None], np.ones(len(rows)))),
                       b_ub=np.zeros(len(rows)),
                       bounds=[(-1.0, 1.0)]*dimension+[(None, None)], method='highs')
    if not proposal.success:
        return None
    values = proposal.x[:-1]
    exact = [arb(float(x)) for x in values]
    margins = [dot(row, exact) for row in rows]
    if not all(margin > 0 for margin in margins):
        return None
    return dict(vector_dyadic=[_dyadic(x) for x in values],
                margin_lower=str(min(m.lower() for m in margins)))


def _star(rows):
    # The fourth homogeneous variable is strictly positive, so division yields
    # a genuine finite center. Both coherent global orientations are permitted.
    positive_scale = [arb(0), arb(0), arb(0), arb(1)]
    for orientation in (1, -1):
        witness = _strict_witness([[orientation*x for x in row] for row in rows]
                                  + [positive_scale])
        if witness is not None:
            homogeneous = [Fraction(*pair) for pair in witness['vector_dyadic']]
            center = [x/homogeneous[3] for x in homogeneous[:3]]
            witness.update(orientation=orientation,
                           center_rational=[[x.numerator, x.denominator] for x in center])
            return witness
    return None


def certify_geometry(cycles, coordinate_balls, require_exposed=True):
    """Prove proper embedding, strict star and optional exposure on a metric pose.

    All returned inequalities hold throughout the input balls. Regularity and
    planarity of the prescribed panels must be established by the metric solver.
    A failure returns undecided, and never an inadmissibility or absence claim.
    """
    faces = coherent_faces(cycles)
    labels = list(dict.fromkeys(v for face in faces for v in face))
    if set(coordinate_balls) != set(labels):
        raise ValueError('Coordinates must cover exactly the face vertices')
    points = {v: list(map(arb, coordinate_balls[v])) for v in labels}
    if any(len(p) != 3 for p in points.values()):
        raise ValueError('Expected three coordinates per vertex')
    result = dict(geometry_certified=False, metric_existence_proved=False,
                  status='undecided', scope='conditional_on_exact_regular_panel_metric_pose',
                  exposed_vertices_required=bool(require_exposed))
    if any(not x.is_finite() for p in points.values() for x in p):
        return dict(result, reason='nonfinite_coordinate_ball')
    first = faces[0]
    anchor = points[first[0]]
    normal = cross(sub(points[first[1]], anchor), sub(points[first[2]], anchor))
    dimension = None
    for v in labels:
        volume = dot(normal, sub(points[v], anchor))
        if volume > 0 or volume < 0:
            dimension = dict(vertices=[*first[:3], v], determinant=str(volume))
            break
    if dimension is None:
        return dict(result, reason='spatial_dimension_undecided')
    star_rows = []
    for face in faces:
        a, b, c = (points[v] for v in face[:3])
        n = cross(sub(b, a), sub(c, a))
        star_rows.append([-x for x in n]+[dot(n, a)])
    star = _star(star_rows)
    if star is None:
        return dict(result, reason='strict_star_undecided')
    exposure = []
    if require_exposed:
        for v in labels:
            witness = _strict_witness([sub(points[v], points[u]) for u in labels if u != v])
            if witness is None:
                return dict(result, reason='vertex_exposure_undecided', vertex=v)
            exposure.append(dict(vertex=v, **witness))
    separators = []
    for (i, face), (j, other) in combinations(enumerate(faces), 2):
        shared = [v for v in face if v in other]
        illegal = len(shared) > 2 or (len(shared) == 2 and any(
            (f.index(shared[0])-f.index(shared[1])) % len(f) not in (1, len(f)-1)
            for f in (face, other)))
        if illegal:
            return dict(result, reason='noncellular_face_intersection', faces=[i, j])

        def feature(v):
            if not shared:
                return points[v]+[arb(1)]
            ray = sub(points[v], points[shared[0]])
            if len(shared) == 2:
                return cross(ray, sub(points[shared[1]], points[shared[0]]))
            return ray

        rows = [feature(v) for v in face if v not in shared]
        rows.extend([-x for x in feature(v)] for v in other if v not in shared)
        witness = _strict_witness(rows)
        if witness is None:
            return dict(result, reason='face_separation_undecided', faces=[i, j])
        separators.append(dict(faces=[i, j], shared_vertices=shared, **witness))
    return dict(result, geometry_certified=True, status='geometry_certified',
                oriented_faces=faces, spatial_dimension=dimension, strict_star=star,
                exposure=exposure, face_separators=separators)


def certify_unique_box(interval_jacobian):
    """Prove at most one full root on a convex box from its interval Jacobian.

    The caller supplies the derivative enclosure throughout the entire box of a
    smooth gauge-fixed system. Any n independent equations suffice for uniqueness
    of a system with m >= n equations. No assertion is made about existence or
    satisfaction of equations omitted by the selected subsystem.
    """
    rows = [list(map(arb, row)) for row in interval_jacobian]
    result = dict(unique_root_proved=False, existence_proved=False)
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError('Expected a nonempty rectangular Jacobian')
    dimension = len(rows[0])
    if len(rows) < dimension:
        return dict(result, reason='underdetermined_jacobian')
    if any(not x.is_finite() for row in rows for x in row):
        return dict(result, reason='nonfinite_jacobian')
    midpoint = np.array([[float(x.mid()) for x in row] for row in rows])
    if not np.isfinite(midpoint).all():
        return dict(result, reason='nonfinite_midpoint')
    _, _, pivots = qr(midpoint.T, pivoting=True, mode='economic')
    indices = [int(i) for i in pivots[:dimension]]
    try:
        inverse = np.linalg.inv(midpoint[indices])
    except np.linalg.LinAlgError:
        return dict(result, reason='singular_midpoint')
    if not np.isfinite(inverse).all():
        return dict(result, reason='nonfinite_preconditioner')
    constant = [[arb(float(x)) for x in row] for row in inverse]
    errors = [[arb(int(i == k))-sum((constant[i][j]*rows[indices[j]][k]
                                    for j in range(dimension)), arb(0))
               for k in range(dimension)] for i in range(dimension)]
    bound = max(sum((abs(x) for x in row), arb(0)).upper() for row in errors)
    if not bound < 1:
        return dict(result, reason='contraction_not_proved', norm_upper=str(bound),
                    subsystem_rows=indices)
    return dict(result, unique_root_proved=True, norm_upper=str(bound), subsystem_rows=indices,
                preconditioner_dyadic=[[_dyadic(x) for x in row] for row in inverse],
                proof='infinity_norm_of_I_minus_CJ_strictly_below_one')
