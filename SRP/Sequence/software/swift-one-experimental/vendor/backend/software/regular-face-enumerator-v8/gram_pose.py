"""Construct and certify a body from exact algebraic Gram coordinates."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

from flint import arb, ctx
import sympy as sp

from exact import atomic_json, face_digest, z
from universal_exact.model import orient
from positive import certify_geometry


def _rational(value):
    value = Fraction(value)
    return sp.Rational(value.numerator, value.denominator)


def _root(record, precision):
    coefficients = [_rational(x) for x in record['field_polynomial']]
    symbol = sp.Symbol('t')
    polynomial = sp.Poly(sum(a*symbol**i for i, a in enumerate(coefficients)), symbol).sqf_part()
    low, high = map(_rational, record['field_interval'])
    if low > high or polynomial.degree() < 1:
        raise ValueError('Invalid generator polynomial or isolator')
    if low == high:
        if polynomial.eval(low) != 0:
            raise ValueError('The rational generator does not satisfy its polynomial')
        return sp.QQ, sp.QQ.from_sympy(low), low, high, None
    if polynomial.eval(low) == 0 or polynomial.eval(high) == 0 or polynomial.count_roots(low, high) != 1:
        raise ValueError('Generator interval must isolate exactly one root strictly inside')
    index = polynomial.count_roots(-sp.oo, low)
    alpha = sp.CRootOf(polynomial, index)
    if alpha.is_Rational:
        return sp.QQ, sp.QQ.from_sympy(alpha), alpha, alpha, None
    field = sp.QQ.algebraic_field(alpha)
    low, high = polynomial.refine_root(low, high, eps=sp.Rational(1, 2**(precision+32)))
    return field, alpha, low, high, int(alpha.index)+1


def _det(rows):
    a, b, c = rows
    return (a[0]*(b[1]*c[2]-b[2]*c[1]) - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def certify_gram_pose(faces, recognition, out_dir=None, precision=384, convert_coordinates=False):
    """Check Gram metric identities and produce a positive body certificate.

    Coefficients use increasing powers of the isolated field generator. The
    coordinate balls are proved enclosures of an existing exact metric pose.
    All metric equalities are decided in the number field, and Arb proves the
    strict geometric predicates. This certificate makes no root-count claim.
    """
    began = monotonic()
    out = Path(out_dir) if out_dir is not None else None
    if out is not None:
        out.mkdir(parents=True, exist_ok=False)
        atomic_json(out / 'recognition.json', recognition)
    faces_hash = face_digest(faces)
    faces = orient(faces)
    labels = recognition['labels']
    if len(labels) != len(set(labels)) or set(labels) != set(v for f in faces for v in f):
        raise ValueError('Gram labels do not match the face list')
    field, alpha, low, high, root_index = _root(recognition, precision)

    def element(coefficients):
        values = [_rational(x) for x in coefficients]
        if field == sp.QQ:
            return field.from_sympy(sum(c*sp.Rational(alpha)**i for i, c in enumerate(values)))
        return field.new([field.dom.from_sympy(v) for v in reversed(values)])

    gram = [[element(c) for c in row] for row in recognition['anchor_gram_coefficients']]
    coordinates = [[element(c) for c in row] for row in recognition['vertex_dot_coordinate_coefficients']]
    if len(gram) != 3 or any(len(row) != 3 for row in gram) or len(coordinates) != len(labels):
        raise ValueError('Expected a three-vector Gram frame and one dot triple per vertex')
    if any(len(row) != 3 for row in coordinates):
        raise ValueError('Invalid vertex dot triple')
    if any(gram[i][j] != gram[j][i] for i in range(3) for j in range(3)):
        raise ValueError('Anchor Gram matrix is not symmetric')
    determinant = _det(gram)
    if determinant == field.zero:
        raise ValueError('Anchor Gram matrix is singular')
    inverse = [[field.zero]*3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            rows = [k for k in range(3) if k != j]
            cols = [k for k in range(3) if k != i]
            minor = (gram[rows[0]][cols[0]]*gram[rows[1]][cols[1]]
                     - gram[rows[0]][cols[1]]*gram[rows[1]][cols[0]])
            inverse[i][j] = (-1)**(i+j)*minor/determinant
    points = dict(zip(labels, coordinates))

    def difference(a, b):
        return [x-y for x, y in zip(a, b)]

    def inner(a, b):
        return sum((a[i]*sum((inverse[i][j]*b[j] for j in range(3)), field.zero)
                    for i in range(3)), field.zero)

    chord_count = 0

    @lru_cache(None)
    def chord(size, separation):
        if separation == 1:
            return field.one
        target = sp.simplify((1-sp.cos(2*sp.pi*separation/size))/(1-sp.cos(2*sp.pi/size)))
        try:
            return field.from_sympy(target)
        except Exception as error:
            raise ValueError('Required regular-face chord lies outside the recognized field') from error

    for face in faces:
        size = len(face)
        for i, j in combinations(range(size), 2):
            delta = difference(points[face[i]], points[face[j]])
            target = chord(size, min(j-i, size-j+i))
            if inner(delta, delta) != target:
                raise ValueError(f'Exact regular-face chord failed for {face[i]}, {face[j]}')
            chord_count += 1
    metric_seconds = monotonic()-began

    def coefficients(value):
        return [sp.Rational(value)] if field == sp.QQ else [sp.Rational(x) for x in value.to_list()]

    def ascending(value):
        return [str(x) for x in reversed(coefficients(value))] or ['0']

    def ball_rational(value):
        return arb(int(value.p))/int(value.q)

    with ctx.workprec(precision):
        root_ball = ball_rational((low+high)/2)+arb(0, ball_rational((high-low)/2))

        @lru_cache(None)
        def enclose(value):
            result = arb(0)
            for coefficient in coefficients(value):
                result = result*root_ball+ball_rational(coefficient)
            return result

        minors = [gram[0][0], gram[0][0]*gram[1][1]-gram[0][1]*gram[1][0], determinant]
        if not all(enclose(value) > 0 for value in minors):
            raise ValueError('Positive definiteness of the Gram matrix was not proved')
        a, b, c = max(faces, key=len)[:3]
        u = difference(points[b], points[a])
        v = difference(points[c], points[a])
        if inner(u, u) != field.one:
            raise ValueError('Canonical first edge is not unit')
        uv = inner(u, v)
        height2 = inner(v, v)-uv*uv
        if not enclose(height2) > 0:
            raise ValueError('Canonical face anchor is degenerate')
        volume = sum((_det([points[f[0]], points[f[j]], points[f[j+1]]])
                      for f in faces for j in range(1, len(f)-1)), field.zero)
        volume_ball = enclose(volume)
        if not (volume_ball > 0 or volume_ball < 0):
            raise ValueError('Coherent outward orientation was not decided')
        sign = field.one if volume_ball > 0 else -field.one
        h = enclose(height2).sqrt()
        frame_height = enclose(determinant).sqrt()
        canonical = {}
        formula = {}
        for label, point in points.items():
            w = difference(point, points[a])
            x = inner(w, u)
            y = inner(w, v)-uv*x
            zz = sign*_det([u, v, w])
            formula[label] = x, y, zz
            canonical[label] = [enclose(x), enclose(y)/h, enclose(zz)/(frame_height*h)]
        geometric = certify_geometry(faces, canonical, require_exposed=True)
        result = dict(status='admissible' if geometric['geometry_certified'] else 'metric_only',
                      positive_certified=bool(geometric['geometry_certified']),
                      metric_existence_proved=True, global_search_complete=False,
                      metric_method='exact number-field Gram identities and positive definiteness',
                      metric_chords_checked=chord_count, geometry=geometric,
                      labels=labels, canonical_anchor=[a,b,c],
                      coordinate_balls={str(v): [str(x) for x in row] for v, row in canonical.items()},
                      coordinates_approx={str(v): [float(x.mid()) for x in row] for v, row in canonical.items()},
                      generator_isolator=[str(low),str(high)],
                      faces_sha256=faces_hash,
                      coordinate_model=dict(schema='srp-v8-algebraic-coordinate-model-1',
                          field_polynomial=[str(_rational(x)) for x in recognition['field_polynomial']],
                          field_interval=[str(low),str(high)],
                          height_squared_coefficients=ascending(height2),
                          frame_determinant_coefficients=ascending(determinant),
                          coordinate_numerators={str(v): [ascending(q) for q in row]
                                                 for v, row in formula.items()},
                          canonical_anchor=[a,b,c]),
                      independent_certificate_replay=False, classification_status='provisional')
    result['stage_seconds'] = dict(metric=metric_seconds, geometry=monotonic()-began-metric_seconds)
    result['coordinate_conversion'] = 'pending' if convert_coordinates else 'not_requested'
    result['seconds'] = monotonic()-began
    if out is not None:
        atomic_json(out / 'result.json', result)

    if convert_coordinates and result['positive_certified']:
        conversion_started = monotonic()
        if field == sp.QQ:
            generator = z.RealVal(str(alpha))
        else:
            polynomial = sp.Poly(alpha.poly).clear_denoms()[1]
            terms = [f'(* {int(coefficient)} (^ x {power[0]}))'
                     for power, coefficient in polynomial.terms()]
            expression = f'(root-obj (+ {" ".join(terms)}) {root_index})'
            variable = z.Real('gram_generator')
            generator = z.parse_smt2_string(f'(assert (= gram_generator {expression}))',
                                             decls={'gram_generator':variable})[0].arg(1)

        @lru_cache(None)
        def exact_value(value):
            expression = z.RealVal(0)
            for coefficient in coefficients(value):
                expression = expression*generator + z.RealVal(str(coefficient))
            return z.simplify(expression)

        exact_h = z.simplify(z.Sqrt(exact_value(height2)))
        exact_frame_height = z.simplify(z.Sqrt(exact_value(determinant)))
        exact_coordinates = {str(label): [exact_value(x).sexpr(),
                             z.simplify(exact_value(y)/exact_h).sexpr(),
                             z.simplify(exact_value(zz)/(exact_frame_height*exact_h)).sexpr()]
                             for label, (x,y,zz) in formula.items()}
        result['coordinates_exact'] = exact_coordinates
        result['coordinate_conversion'] = 'complete'
        result['stage_seconds']['coordinate_conversion'] = monotonic()-conversion_started
    result['seconds'] = monotonic()-began
    if out is not None:
        atomic_json(out / 'result.json', result)
    return result
