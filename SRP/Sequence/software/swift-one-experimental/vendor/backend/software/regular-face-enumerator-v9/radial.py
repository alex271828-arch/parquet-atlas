"""Certify strict-star embedding by the winding of each projected vertex link.

For an oriented regular-panel sphere and a strict inward center, radial projection
is orientation preserving on each convex panel and locally injective across each
edge. At a vertex each successive projected tangent ray turns through an angle
in (0, pi). The projection is locally a homeomorphism there precisely when the
sum is 2*pi. If every link winds once, the map is a covering of the sphere and
hence a homeomorphism. Winding is constant throughout the convex strict kernel.

All predicates here are conditional on exact panel regularity and planarity.
"""
from fractions import Fraction
from functools import lru_cache
import importlib.util
from itertools import combinations
from pathlib import Path

from flint import arb

BASE = Path(__file__).resolve().parent.parent / 'regular-face-enumerator-v8'


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


z = _load('_v9_radial_runtime', BASE/'runtime.py').load_z3()
_exact = _load('_v9_radial_separation', BASE/'universal_exact/geometry.py')
_balls = _load('_v9_radial_ball_separation', BASE/'positive.py')


def sub(a, b):
    return [x-y for x,y in zip(a,b)]


def cross(a, b):
    return [a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3)]


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def determinant(points, center, v, a, b):
    """det(p_v-o,p_a-o,p_b-o), written as an affine function of o."""
    return dot(cross(sub(points[a],points[v]), sub(points[b],points[v])),
               sub(points[v], center))


@lru_cache(maxsize=64)
def _structure(cycles):
    faces = _balls.coherent_faces(cycles)
    for (i,f),(j,g) in combinations(enumerate(faces),2):
        shared = set(f).intersection(g)
        if len(shared)>2:
            return faces, {}, (i,j)
        if len(shared)==2:
            a,b = shared
            if any((p.index(a)-p.index(b))%len(p) not in (1,len(p)-1) for p in (f,g)):
                return faces, {}, (i,j)
    successor = {}
    for face in faces:
        for i,v in enumerate(face):
            successor.setdefault(v,{})[face[(i+1)%len(face)]] = face[i-1]
    links = {}
    for v,table in successor.items():
        first = next(iter(table))
        link = [first]
        while table[link[-1]] != first:
            link.append(table[link[-1]])
        links[v] = link
    return faces, links, None


def _topology(cycles):
    return _structure(tuple(tuple(face) for face in cycles))


def _clauses(v, link):
    """Each clause is an OR of strictly positive oriented determinants."""
    n = len(link)
    if n <= 4:
        # Each turn is strictly less than pi, so the total cannot reach 4*pi.
        return
    if n == 5:
        # A double turn makes every two successive angles sum to more than pi.
        # A single turn makes at least one such pair sum to less than pi.
        yield [(v,link[i],link[(i+2)%n]) for i in range(n)]
        return
    # Exclude the first tangent ray from every closed nonincident sector.
    # A repeated ray on a sector boundary must fail the strict outside test.
    for i in range(1,n-1):
        yield [(v,link[0],link[i]), (v,link[i+1],link[0])]


def symbolic_groups(points, oriented_faces):
    """Exact existential geometry groups. The first group uses one common center."""
    faces, links, illegal = _topology(oriented_faces)
    center = [z.Real(f'radial_center_{i}') for i in range(3)]
    constraints = [determinant(points,center,*f[:3]) > 0 for f in faces]
    if illegal is not None:
        constraints.append(z.BoolVal(False))
    else:
        for v,link in links.items():
            for clause in _clauses(v,link):
                constraints.append(z.Or(*[determinant(points,center,*t)>0 for t in clause]))
    groups = [('radial_star_embedding',constraints)]
    for index,v in enumerate(sorted(points)):
        direction = [z.Real(f'radial_expose_{index}_{j}') for j in range(3)]
        rows = [dot(direction,sub(points[v],points[u])) >= 1 for u in points if u != v]
        groups.append((f'expose_{v}',rows))
    return groups


def _exact_numeral(text):
    variable = z.Real('radial_witness_component')
    assertion = z.parse_smt2_string(f'(assert (= radial_witness_component {text}))',
                                    decls={'radial_witness_component':variable})[0]
    value = z.simplify(assertion.arg(1))
    if not (z.is_rational_value(value) or z.is_algebraic_value(value)):
        raise ArithmeticError('The separation witness did not contain an exact numeral')
    return value


def _winding(points, links, center, orientation, positive, encode):
    evidence = []
    for v,link in links.items():
        for clause in _clauses(v,link):
            values = []
            for triple in clause:
                value = orientation*determinant(points,center,*triple)
                if positive(value):
                    evidence.append(dict(triple=list(triple), determinant=encode(value)))
                    break
                values.append(encode(value))
            else:
                return None, dict(vertex=v, tested_triples=[list(t) for t in clause], determinants=values)
    return evidence, None


def _star_rows(points, faces):
    rows = []
    for face in faces:
        a,b,c = [points[v] for v in face[:3]]
        normal = cross(sub(b,a),sub(c,a))
        rows.append([*(-v for v in normal), dot(normal,a)])
    return rows


def classify(points, oriented_faces):
    """Classify one exact metric pose in the outward gauge. Return group index or None."""
    faces, links, illegal = _topology(oriented_faces)
    if illegal is not None:
        return 0, dict(reason='noncellular_face_intersection', faces=list(illegal))
    rows = _star_rows(points,faces) + [[z.RealVal(0)]*3+[z.RealVal(1)]]
    possible, homogeneous = _exact.separate(rows)
    if not possible:
        return 0, dict(reason='no_strict_inward_center', dependence=homogeneous)
    coordinates = list(map(_exact_numeral,homogeneous))
    center = [z.simplify(x/coordinates[3]) for x in coordinates[:3]]
    winding, failure = _winding(points,links,center,1,_exact.positive,
                               lambda x:z.simplify(x).sexpr())
    exact_center = [c.sexpr() for c in center]
    if failure:
        # The strict kernel is convex. Every strict center has the same winding.
        return 0, dict(reason='radial_link_wraps', center=exact_center, **failure)
    result = {'radial_star_embedding':dict(center=exact_center,winding=winding)}
    for index,v in enumerate(sorted(points),1):
        possible, witness = _exact.separate([sub(points[v],points[u]) for u in points if u!=v])
        if not possible:
            return index, dict(reason='unexposed_vertex',vertex=v,dependence=witness)
        result[f'expose_{v}'] = witness
    return None, result


def certify_geometry(cycles, coordinate_balls, require_exposed=True):
    """Prove geometric inequalities on enclosures of an exact regular metric pose."""
    faces, links, illegal = _topology(cycles)
    outcome = dict(geometry_certified=False, metric_existence_proved=False, status='undecided',
                   scope='conditional_on_exact_regular_panel_metric_pose',
                   exposed_vertices_required=bool(require_exposed))
    labels = {v for face in faces for v in face}
    if coordinate_balls.keys() != labels:
        raise ValueError('Coordinate labels do not match the input faces')
    points = {v:list(map(arb,row)) for v,row in coordinate_balls.items()}
    if any(len(row)!=3 for row in points.values()):
        raise ValueError('Expected three coordinate balls per vertex')
    if illegal is not None:
        return dict(outcome,reason='noncellular_face_intersection',faces=list(illegal))
    if not all(x.is_finite() for row in points.values() for x in row):
        return dict(outcome,reason='nonfinite_coordinate_ball')
    star = _balls._star(_star_rows(points,faces))
    if star is None:
        return dict(outcome,reason='strict_star_undecided')
    center = [arb(a)/b for a,b in star['center_rational']]
    winding,failure = _winding(points,links,center,star['orientation'],lambda x:x>0,str)
    if failure:
        return dict(outcome,reason='radial_link_undecided',**failure)
    exposure = []
    if require_exposed:
        for v in sorted(points):
            witness = _balls._strict_witness([sub(points[v],points[u]) for u in points if u!=v])
            if witness is None:
                return dict(outcome,reason='vertex_exposure_undecided',vertex=v)
            exposure.append(dict(vertex=v,**witness))
    return dict(outcome,geometry_certified=True,status='geometry_certified',oriented_faces=faces,
                strict_star=star,radial_winding=winding,exposure=exposure,
                embedding_method='single_winding_vertex_links')
