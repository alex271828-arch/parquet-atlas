"""Structural seed discovery and exhaustive 5/5/n corona realizations.

The fast path recognizes a metric-complex pattern, not a candidate identifier.
Its formulas enumerate the full real solution set, including singular cases.
No coordinates or solution records from previous runs are read.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb
import sympy as S
from flint import ctx
from corona_incidence import _edge, corona_patterns
from .arithmetic import interval
from .polygon import edge_transverse_coefficients as _polygon_coefficients


def _ball(e):
    # Seed domain inequalities share the same outward evaluator and precision
    # keyed cache as all later geometry and algebraic coefficient decisions.
    return interval(e, max(ctx.prec, 256))


def _strict(e, expected):
    value = _ball(e)
    if expected == 1 and value > 0:
        return
    if expected == -1 and value < 0:
        return
    if expected == 0 and (value > 0 or value < 0):
        return
    raise ArithmeticError('Corona domain is not certified: ' + str(e))


def _cyclic(face):
    face = tuple(face)
    return min(w[k:] + w[:k] for w in (face, face[::-1]) for k in range(len(w)))


def _line_ellipse(A, B, C, radius_squared, compact=False):
    _strict(A, 0)
    # Preserve the radical construction as a small expression DAG. Expanding
    # W=h/a on the heptagon branch creates a huge, entirely artificial rational
    # expression. No expanded polynomial is needed for these exact identities.
    M = B*B + 3*A*A
    R = 3*A*A*(M*radius_squared-C*C)
    if compact:
        # The hexagon constants lie in a small radical field. Cancelling here
        # avoids propagating removable nested expressions through later growth.
        # Do not do this on the substantially larger heptagon expressions.
        M, R = S.simplify(M), S.simplify(R)
    _strict(M, 1)
    _strict(R, 1)
    for sg in (-1, 1):
        z = (B*C + sg*S.sqrt(R))/M
        w = (C-B*z)/A
        if compact:
            w, z = S.simplify(w), S.simplify(z)
        yield sg, w, z


def _quotient(numerator, denominator):
    # Inverting a large Add normally asks SymPy whether it is a perfect power,
    # triggering expensive numerical assumptions about nested radicals. The
    # domain was already proved above; retain the exact quotient unevaluated.
    return S.Mul(numerator, S.Pow(denominator, -1, evaluate=False), evaluate=False)


def corona_scalars(n):
    """Every gauged metric scalar solution for the recognized family.

    Strict domains are certified from exact expressions. Equality follows
    from the complete projective determinant split in docs/SEED-PROOF.txt.
    """
    if n not in (5, 6, 7):
        raise ValueError('The explicit proved corona family is n=5,6,7')
    c = (1-S.sqrt(5))/4
    d = c if n == 5 else -S.cos(2*S.pi/n)
    s2 = S.simplify(1-c*c)
    q2 = 1-d*d
    s, L = S.sqrt(s2), S.sqrt(3)*S.sqrt(s2)
    result = []
    _strict(1-4*c*d, 1)
    for side in (-1, 1):
        w1, w2 = c+side, -c-side
        z2 = S.simplify((3*s2-w1*w1)/3)
        _strict(z2, 1)
        for zs in (-1, 1):
            z = zs*S.sqrt(z2)
            A, B, C = c-w1/3, 2*z, 1-c*d-d*w1
            for rs, w3, z3 in _line_ellipse(A, B, C, q2, compact=n == 6):
                result.append(dict(id=f'E_{side:+d}_{zs:+d}_{rs:+d}',
                    family='exceptional', w1=w1, w2=w2, w3=w3,
                    z1=z, z2=z, z3=z3))
    for rs in (-1, 1):
        r = (2*s+rs*S.sqrt(3))/(s-S.sqrt(3)*c)
        a = (c-L/3)*r-(c+L/3)
        h = (1-c*d-d*L)*r-(1-c*d+d*L)
        _strict(r, 1)
        _strict(a, -1)
        if n == 5:
            W = c-rs
        elif n == 6:
            # Exact reductions of h/a on the two projective branches.
            # The larger-r branch has z3²=(sqrt(5)-3)/3<0; the smaller
            # branch has z3²=2/3. Neither is a hidden tangent or zero case.
            W = -S.Rational(1,2) if rs == -1 else S.Rational(1,2)-S.sqrt(5)
        else:
            W = h/a
        Z2 = q2-W*W/3
        if _ball(Z2) < 0:
            continue
        _strict(Z2, 1)
        for zs in (-1, 1):
            Z = zs*S.sqrt(Z2)
            A, B, C = d-W/3, 2*Z, 1-c*d-c*W
            for root_sign, w1, z1 in _line_ellipse(A, B, C, s2, compact=n == 6):
                _strict(z1, 0)
                _strict(L+w1, 0)
                t = S.sqrt(3)*z1/(L+w1)
                t2 = r*t
                _strict(1-r*t*t, 0)
                if n == 6:
                    # The other intersection with the same line, reflected in
                    # w, is exactly the second pentagon. These compact formulas
                    # satisfy all three corner equations identically; see the
                    # hexagon proof. Avoid an unnecessary half-angle quotient.
                    z2 = S.simplify((B*C-root_sign*S.sqrt(S.sqrt(5)/3))/3)
                    w2 = S.simplify(3*(C-B*z2))
                else:
                    w2 = _quotient(L*(1-t2*t2), 1+t2*t2)
                    z2 = _quotient(2*s*t2, 1+t2*t2)
                result.append(dict(id=f'G_{rs:+d}_{zs:+d}_{root_sign:+d}',
                    family='regular', w1=w1, w2=w2, w3=W,
                    z1=z1, z2=z2, z3=Z))
    assert len(result) == (16 if n == 5 else 12)
    keys = ('w1', 'w2', 'w3', 'z1', 'z2', 'z3')
    for i, pose in enumerate(result):
        for previous in result[:i]:
            assert any(not (_ball(pose[k])-_ball(previous[k])).contains(0) for k in keys)
    return result



def corona_coordinates(faces, pattern, scalar):
    A, B, C = pattern['base_vertices']
    half = S.Rational(1, 2)
    rt3 = S.sqrt(3)
    points = {A: (S.Integer(0),)*3, B: (S.Integer(1), S.Integer(0), S.Integer(0)),
              C: (half, rt3/2, S.Integer(0))}
    w1, w2, w3 = (scalar[k] for k in ('w1', 'w2', 'w3'))
    z1, z2, z3 = (scalar[k] for k in ('z1', 'z2', 'z3'))
    transverse = [(S.Integer(0), w1/rt3, z1),
                  (-w2/2, w2/(2*rt3), z2),
                  (-w3/2, -w3/(2*rt3), z3)]
    for fi, start, end, trans in zip(pattern['polygon_faces'], (A, A, B), (B, C, C), transverse):
        face = list(faces[fi])
        j = face.index(start)
        face = face[j:]+face[:j]
        if face[1] != end:
            face = [face[0]]+face[:0:-1]
        assert face[1] == end
        origin = points[start]
        edge = tuple(b-a for a, b in zip(origin, points[end]))
        for v, (x, y) in zip(face[2:], _polygon_coefficients(len(face))[2:]):
            assert v not in points
            points[v] = tuple(o+x*e+y*t for o, e, t in zip(origin, edge, trans))
    assert sorted(points) == pattern['vertex_labels']
    return points


def _connected_subsets(adjacency, maximum):
    """Unique connected subsets, with their least face as fixed root."""
    def visit(chosen, available, forbidden):
        yield tuple(chosen)
        if len(chosen) == maximum:
            return
        available, forbidden = set(available), set(forbidden)
        while available:
            v = min(available)
            available.remove(v)
            enlarged = (available | adjacency[v])-set(chosen)-forbidden-{v}
            yield from visit(chosen+[v], enlarged, forbidden)
            forbidden.add(v)
    for root in range(len(adjacency)):
        yield from visit([root], {v for v in adjacency[root] if v > root}, set(range(root+1)))


def _angle(n):
    return Fraction(n-2, n)


def _triangle_diagonal_interval(a, b):
    return abs(a-b), min(a+b, 2-a-b)


def _classify_flexible_core(faces, sets, chosen):
    """A proof rule applying to EVERY proper realization, or None."""
    centre = set.intersection(*(sets[i] for i in chosen))
    if len(centre) == 1 and len(chosen) in (4, 5):
        centre = next(iter(centre))
        adjacency = {i: [j for j in chosen if i != j and len(sets[i] & sets[j]) == 2] for i in chosen}
        if any(len(v) != 2 for v in adjacency.values()):
            return None
        cycle = [min(chosen)]
        while len(cycle) < len(chosen):
            following = [v for v in adjacency[cycle[-1]] if v not in cycle]
            if not following:
                return None
            cycle.append(min(following))
        if cycle[0] not in adjacency[cycle[-1]]:
            return None
        rays = []
        for a, b in zip(cycle, cycle[1:]+cycle[:1]):
            joint = (sets[a] & sets[b])-{centre}
            if len(joint) != 1:
                return None
            rays.append(next(iter(joint)))
        if len(set(rays)) != len(chosen):
            return None
        for j, i in enumerate(cycle):
            expected = {centre, rays[j-1], rays[j]}
            actual = sets[i] & set.union(*(sets[k] for k in chosen if k != i))
            loc = faces[i].index(centre)
            if actual != expected or {faces[i][loc-1], faces[i][(loc+1) % len(faces[i])]} != expected-{centre}:
                return None
        angles = [_angle(len(faces[i])) for i in cycle]
        if len(chosen) == 4:
            a, b = _triangle_diagonal_interval(*angles[:2])
            c, d = _triangle_diagonal_interval(*angles[2:])
            lo, hi = max(a, c), min(b, d)
            if 0 < lo < hi < 1:
                return 'four_face_spherical_star'
        else:
            signed_sums = (sum(s*a for s, a in zip(signs, angles)) for signs in product((-1, 1), repeat=5))
            if all(x % 2 != 0 for x in signed_sums):
                return 'five_face_spherical_star'
        return None
    if len(chosen) != 5:
        return None
    polygons = [i for i in chosen if len(faces[i]) > 3]
    triangles = [i for i in chosen if len(faces[i]) == 3]
    if len(polygons) != 3 or len(triangles) != 2:
        return None
    intersections = [sets[a] & sets[b] for a, b in combinations(polygons, 2)]
    if any(len(x) != 1 for x in intersections):
        return None
    base = set.union(*intersections)
    if len(base) != 3:
        return None
    if any(len(sets[i] & base) != 2 or not _edge(faces[i], *(sets[i] & base)) for i in polygons):
        return None
    corners = []
    for ti in triangles:
        corner = sets[ti] & base
        if len(corner) != 1:
            return None
        v = next(iter(corner))
        corners.append(v)
        for pi in polygons:
            common = sets[ti] & sets[pi]
            if v in sets[pi]:
                if len(common) != 2 or not _edge(faces[ti], *common) or not _edge(faces[pi], *common):
                    return None
            elif common:
                return None
        if not sets[ti] <= set.union(*(sets[i] for i in polygons)):
            return None
    if len(set(corners)) != 2 or sets[triangles[0]] & sets[triangles[1]]:
        return None
    intervals = [_triangle_diagonal_interval(_angle(len(faces[i])), Fraction(1, 3)) for i in polygons]
    lo, hi = max(x[0] for x in intervals), min(x[1] for x in intervals)
    if 0 < lo < hi < 1:
        return 'three_polygon_two_triangle_open_corona'
    return None


def prove_lower_bound(faces, maximum=5, progress=None):
    """Exhaustive connected-subset incidence classification through maximum.

    Disconnected assemblies flex by moving a component. A failure to classify
    an exceptional core means minimum_proved=False, never an assumed flex.
    """
    faces = [list(f) for f in faces]
    sets = list(map(set, faces))
    for a, b in combinations(range(len(faces)), 2):
        common = sets[a] & sets[b]
        if len(common) > 2 or (len(common) == 2 and not (_edge(faces[a], *common) and _edge(faces[b], *common))):
            return dict(proved=False, reason='Unsupported pair incidence for proper-flex openness proof')
    adjacency = [{j for j in range(len(faces)) if j != i and sets[i] & sets[j]} for i in range(len(faces))]
    masks = [sum(1 << v for v in f) for f in faces]
    connected = Counter()
    swivel = Counter()
    exceptions = Counter()
    unknown = []
    for chosen in _connected_subsets(adjacency, maximum):
        if len(chosen) < 2:
            continue
        connected[len(chosen)] += 1
        movable = False
        for i in chosen:
            union = 0
            for j in chosen:
                if i != j:
                    union |= masks[j]
            if (masks[i] & union).bit_count() <= 2:
                movable = True
                break
        if movable:
            swivel[len(chosen)] += 1
            continue
        kind = _classify_flexible_core(faces, sets, chosen)
        if kind:
            exceptions[kind] += 1
        else:
            unknown.append(sorted(chosen))
    report = dict(proved=not unknown, through_face_count=maximum,
        all_subsets_covered=sum(comb(len(faces), k) for k in range(2, maximum+1)),
        connected_subsets_examined=dict(connected), movable_face_cases=dict(swivel),
        flexible_exception_counts=dict(exceptions), unclassified_cores=unknown,
        disconnected_case='Each disconnected component can move relative to the others.',
        proof='docs/MINIMUM-PROOF.txt')
    if progress:
        progress('seed_lower_bound', {k:v for k,v in report.items() if k != 'unclassified_cores'})
    return report


def find_seed(faces, algebra_backend=None, progress=None):
    """Choose a tractable finite seed, with an explicit minimum-status record."""
    patterns = corona_patterns(faces)
    if patterns:
        pattern = patterns[0]
        n = pattern['polygon_sizes'][2]
        if progress:
            progress('seed_pattern', dict(face_indices=pattern['face_indices'], polygon_sizes=pattern['polygon_sizes']))
        poses = [dict(id=p['id'], points=corona_coordinates(faces, pattern, p),
                      scalar_construction={k:v for k,v in p.items() if k not in ('id', 'family')})
                 for p in corona_scalars(n)]
        lower = prove_lower_bound(faces, 5, progress)
        return dict(face_indices=pattern['face_indices'], poses=poses, exhaustive=True,
                    minimum_proved=lower['proved'], lower_bound=lower,
                    discovery=dict(method='recognized six-face metric-complex pattern', pattern=pattern,
                                   copies_found=len(patterns),
                                   selection='earliest omitted central triangle, then lexicographic face indices among proved tractable six-face coronas'),
                    identity_justification='The complete projective determinant split and regular-polygon affine reconstruction in docs/SEED-PROOF.txt.',
                    proof='docs/SEED-PROOF.txt')
    if algebra_backend is None:
        return dict(status='unresolved', exhaustive=False, minimum_proved=False,
                    reason='No recognized finite seed; a general exact algebraic backend is required.')
    return algebra_backend.find_seed(faces, progress=progress)
