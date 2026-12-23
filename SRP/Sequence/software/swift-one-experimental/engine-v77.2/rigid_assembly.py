"""Complete finite assembly of two exact pieces using lifted distance equations.

The pieces are supplied with fixed labels and exact coordinates.  No observed
symmetry, convexity, regularity of the interface, or numerical rank is assumed.
Every interface plane and every linear rank is checked exactly.

For interface coordinates a,b in R^2, the connecting distance equation is
    -2 a^T M b - 2 a^T t + 2 b^T u + s = d^2-|a|^2-|b|^2,
where M is the upper 2-by-2 block of an orthogonal placement, t is its planar
translation, u is the planar part of R^T translation, and s=|translation|^2.
These are nine LINEAR unknowns.  A zero/one-dimensional affine solution is
completed by det(I-M^T M)=0.  Both normal signs and both translation signs are
retained, including the important M^T M=I branch without dividing by a height.
Nonplanar interfaces use the same lift with all 16 variables (R,t,R^T t,|t|^2)
and quadratic orthogonality/consistency equations. Higher-dimensional or
identically-zero closing systems remain explicitly open.
"""
from itertools import combinations, combinations_with_replacement
from time import monotonic
import runtime

A = runtime.A


class Unsupported(Exception):
    pass


def _check_time(deadline):
    if deadline is not None and monotonic() >= deadline:
        raise TimeoutError('rigid-piece assembly time allowance')


def _dot(a, b):
    return sum((x*y for x, y in zip(a, b)), A())


def _sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


def _frame(points, labels, deadline):
    labels = sorted(labels)
    if len(labels) < 3:
        raise Unsupported('fewer than three interface vertices')
    origin = points[labels[0]]
    u = next((_sub(points[v], origin) for v in labels[1:]
              if any(_sub(points[v], origin))), None)
    if u is None:
        raise Unsupported('coincident interface vertices')
    normal = None
    for v in labels[1:]:
        _check_time(deadline)
        n = _cross(u, _sub(points[v], origin))
        if any(n):
            normal = n
            break
    if normal is None:
        raise Unsupported('collinear interface vertices')
    length, normal_length = _dot(u, u).sqrt(), _dot(normal, normal).sqrt()
    e1 = tuple(x/length for x in u)
    e3 = tuple(x/normal_length for x in normal)
    e2 = _cross(e3, e1)
    basis = (e1, e2, e3)
    local = {}
    for v, point in points.items():
        _check_time(deadline)
        local[v] = tuple(_dot(_sub(point, origin), e) for e in basis)
    planar = not any(local[v][2] for v in labels)
    return origin, basis, local, planar


def _linear_family(rows, rhs, deadline):
    """Exact RREF; None means inconsistent, otherwise (point,directions)."""
    if not rows:
        raise Unsupported('no connecting metric constraints')
    n = len(rows[0])
    matrix = [list(row)+[value] for row, value in zip(rows, rhs)]
    pivots = []
    for col in range(n):
        _check_time(deadline)
        pivot = next((i for i in range(len(pivots), len(matrix))
                      if matrix[i][col]), None)
        if pivot is None:
            continue
        row = len(pivots)
        matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        scale = matrix[row][col]
        matrix[row][col] = A(1)
        for j in range(col+1, n+1):
            matrix[row][j] /= scale
        for i in range(len(matrix)):
            _check_time(deadline)
            if i != row and matrix[i][col]:
                scale = matrix[i][col]
                matrix[i][col] = A()
                for j in range(col+1, n+1):
                    if matrix[row][j]:
                        matrix[i][j] -= scale*matrix[row][j]
        pivots.append(col)
    if any(not any(row[:n]) and row[n] for row in matrix):
        return None
    free = [j for j in range(n) if j not in pivots]
    point = [A() for _ in range(n)]
    for i, j in enumerate(pivots):
        point[j] = matrix[i][n]
    directions = []
    for j in free:
        vector = [A() for _ in range(n)]
        vector[j] = A(1)
        for i, k in enumerate(pivots):
            vector[k] = -matrix[i][j]
        directions.append(vector)
    return point, directions


def _trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return p


def _add(p, q, factor=1):
    result = [A() for _ in range(max(len(p), len(q)))]
    for i, c in enumerate(p):
        result[i] += c
    for i, c in enumerate(q):
        result[i] += c*factor
    return _trim(result)


def _mul(p, q):
    if not p or not q:
        return []
    result = [A() for _ in range(len(p)+len(q)-1)]
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return _trim(result)


def _divrem(p, q):
    p, q = _trim(p), _trim(q)
    if not q:
        raise ZeroDivisionError('zero polynomial')
    quotient = [A() for _ in range(max(0, len(p)-len(q)+1))]
    while p and len(p) >= len(q):
        k, c = len(p)-len(q), p[-1]/q[-1]
        quotient[k] = c
        for i, x in enumerate(q):
            p[k+i] -= c*x
        p = _trim(p)
    return _trim(quotient), p


def _evaluate(p, x):
    value = A()
    for c in reversed(p):
        value = value*x+c
    return value


def _roots(p, deadline):
    """All distinct real roots; exact arithmetic and final unsat coverage."""
    p = _trim(p)
    if not p:
        raise Unsupported('identically zero planar assembly closing polynomial')
    if len(p) == 1:
        return []
    derivative = [i*p[i] for i in range(1, len(p))]
    a, b = p, derivative
    while b:
        _check_time(deadline)
        a, b = b, _divrem(a, b)[1]
    p, remainder = _divrem(p, a)
    if remainder:
        raise ArithmeticError('assembly square-free division failed')
    if len(p) == 2:
        return [-p[0]/p[1]]
    if len(p) == 3:
        discriminant = p[1]*p[1]-4*p[2]*p[0]
        if discriminant.sign() < 0:
            return []
        if not discriminant:
            return [-p[1]/(2*p[2])]
        root = discriminant.sqrt()
        return [(-p[1]-root)/(2*p[2]), (-p[1]+root)/(2*p[2])]
    if len(p) > 5:
        raise ArithmeticError('planar assembly polynomial exceeds degree four')
    # The retained exact backend already owns both numeral/root conventions.
    from trivalent_geometry import fixed_points
    from local_exact import qqbar
    z = runtime.load_z3()
    coefficients = fixed_points({0: tuple(p)})[0]
    variable = z.Real('rigid_piece_parameter')
    value = z.RealVal(0)
    for c in reversed(coefficients):
        value = value*variable+c
    solver = z.SolverFor('QF_NRA')
    solver.add(value == 0)
    roots = []
    while True:
        _check_time(deadline)
        if deadline is not None:
            solver.set(timeout=max(1, int(1000*(deadline-monotonic()))))
        verdict = solver.check()
        if verdict == z.unsat:
            return roots
        if verdict != z.sat:
            reason = solver.reason_unknown()
            if 'timeout' in reason.lower() or 'cancel' in reason.lower():
                raise TimeoutError('exact planar assembly root cover: '+reason)
            raise Unsupported('exact planar assembly root cover: '+reason)
        numeral = solver.model().eval(variable, model_completion=True)
        root = qqbar(numeral)
        if _evaluate(p, root) or any(root == old for old in roots):
            raise ArithmeticError('incorrect or repeated assembly root')
        roots.append(root)
        if len(roots) > len(p)-1:
            raise ArithmeticError('too many distinct assembly roots')
        solver.add(variable != numeral)


def _closing_polynomial(point, direction):
    m = [[point[i], direction[i]] for i in range(4)]
    aa = _add([A(1)], _add(_mul(m[0], m[0]), _mul(m[2], m[2])), -1)
    bb = _add([A(1)], _add(_mul(m[1], m[1]), _mul(m[3], m[3])), -1)
    ab = _add(_mul(m[0], m[1]), _mul(m[2], m[3]))
    return _add(_mul(aa, bb), _mul(ab, ab), -1)


def _complete_pose(x):
    """Enumerate every O(3) completion and translation, including zero height."""
    m = ((x[0], x[1]), (x[2], x[3]))
    a, b, s = x[4:6], x[6:8], x[8]
    d0 = 1-m[0][0]*m[0][0]-m[1][0]*m[1][0]
    d1 = 1-m[0][1]*m[0][1]-m[1][1]*m[1][1]
    off = -m[0][0]*m[0][1]-m[1][0]*m[1][1]
    if d0.sign() < 0 or d1.sign() < 0 or d0*d1 != off*off:
        return []
    if d0:
        root = d0.sqrt()
        normals = [(root, off/root), (-root, -off/root)]
    elif d1:
        root = d1.sqrt()
        normals = [(A(), root), (A(), -root)]
    else:
        if off:
            return []
        normals = [(A(), A())]
    delta = [b[j]-sum((m[i][j]*a[i] for i in range(2)), A()) for j in range(2)]
    results = []
    for w in normals:
        if any(w):
            j = next(j for j in range(2) if w[j])
            heights = [delta[j]/w[j]]
        else:
            if any(delta):
                continue
            square = s-_dot(a, a)
            if square.sign() < 0:
                continue
            heights = [A()] if not square else [square.sqrt(), -square.sqrt()]
        c0, c1 = (m[0][0], m[1][0], w[0]), (m[0][1], m[1][1], w[1])
        if _dot(c0, c0) != 1 or _dot(c1, c1) != 1 or _dot(c0, c1):
            raise ArithmeticError('incorrect orthogonal assembly completion')
        c2 = _cross(c0, c1)
        for height in heights:
            if any(delta[j] != w[j]*height for j in range(2)):
                continue
            translation = (a[0], a[1], height)
            if _dot(translation, translation) != s:
                continue
            for sign in (-1, 1):
                columns = (c0, c1, tuple(sign*q for q in c2))
                results.append((columns, translation))
    return results


def _full_polynomials(point, direction):
    """Orthogonality and lifted-variable consistency for the 16-variable lift."""
    x = [[p, q] for p, q in zip(point, direction)]
    rows = []
    for j in range(3):
        for k in range(j, 3):
            p = [A(-int(j == k))]
            for i in range(3):
                p = _add(p, _mul(x[3*i+j], x[3*i+k]))
            rows.append(p)
        p = x[12+j]
        for i in range(3):
            p = _add(p, _mul(x[3*i+j], x[9+i]), -1)
        rows.append(p)
    p = x[15]
    for i in range(3):
        p = _add(p, _mul(x[9+i], x[9+i]), -1)
    rows.append(p)
    return [_trim(p) for p in rows]


def _full_pose(x):
    columns = tuple(tuple(x[3*i+j] for i in range(3)) for j in range(3))
    translation = tuple(x[9:12])
    if any(_dot(columns[j], columns[k]) != int(j == k)
           for j in range(3) for k in range(j, 3)):
        return []
    if any(_dot(columns[j], translation) != x[12+j] for j in range(3)):
        return []
    if _dot(translation, translation) != x[15]:
        return []
    return [(columns, translation)]


def _mixed_polynomials(point, direction):
    """A planar attachment and a spatial attachment: 12 lifted variables."""
    x = [[p, q] for p, q in zip(point, direction)]
    rows = []
    for i in range(2):
        for j in range(i, 2):
            p = [A(-int(i == j))]
            for k in range(3):
                p = _add(p, _mul(x[3*i+k], x[3*j+k]))
            rows.append(p)
        p = x[6+i]
        for j in range(3):
            p = _add(p, _mul(x[3*i+j], x[8+j]), -1)
        rows.append(p)
    p = x[11]
    for i in range(3):
        p = _add(p, _mul(x[8+i], x[8+i]), -1)
    rows.append(p)
    return [_trim(p) for p in rows]


def _mixed_pose(x):
    rows = (tuple(x[:3]), tuple(x[3:6]))
    a, u, s = x[6:8], x[8:11], x[11]
    if any(_dot(rows[i], rows[j]) != int(i == j)
           for i in range(2) for j in range(i, 2)):
        return []
    if any(_dot(rows[i], u) != a[i] for i in range(2)) or _dot(u, u) != s:
        return []
    normal = _cross(*rows)
    result = []
    for sign in (-1, 1):
        row3 = tuple(sign*v for v in normal)
        translation = (a[0], a[1], _dot(row3, u))
        columns = tuple((rows[0][j], rows[1][j], row3[j]) for j in range(3))
        if _dot(translation, translation) != s:
            raise ArithmeticError('incorrect mixed-interface translation norm')
        result.append((columns, translation))
    return result


def _closure_values(x, kind):
    if kind == 'mixed':
        rows = (x[:3], x[3:6])
        return [_dot(rows[i], rows[j])-int(i == j) for i in range(2) for j in range(i, 2)]+[
            _dot(rows[i], x[8:11])-x[6+i] for i in range(2)]+[_dot(x[8:11], x[8:11])-x[11]]
    columns = [tuple(x[3*i+j] for i in range(3)) for j in range(3)]
    return [_dot(columns[j], columns[k])-int(j == k) for j in range(3) for k in range(j, 3)]+[
        _dot(columns[j], x[9:12])-x[12+j] for j in range(3)]+[_dot(x[9:12], x[9:12])-x[15]]


def _quadratic_system_parameters(evaluate, count, deadline):
    """Solve a quadratic system by exact linear lifting with strict progress.

    The evaluator contains only degree-at-most-two polynomials. Temporarily
    independent monomials give necessary linear equations; reconstructing ALL
    product identities makes the reduction equivalent. If their affine family
    has fewer parameters, apply this same rule to those identities. Recursion
    therefore strictly decreases dimension and cannot silently subdivide or
    sample a continuous family. Every original solution maps into the lifted
    affine family and satisfies its product identities. Conversely, a lifted
    point satisfying every identity is exactly the monomial vector of its
    first count entries. The recursive affine reconstruction therefore covers
    precisely the original solutions whenever it finishes. Evaluators supply
    exact algebraic scalars. None means inconclusive, [] proved absence.
    """
    _check_time(deadline)
    if not count:
        return [] if any(evaluate([])) else [[]]
    pairs = list(combinations_with_replacement(range(count), 2))
    zero = evaluate([0]*count)
    linear, squares = [], []
    for i in range(count):
        _check_time(deadline)
        values = [0]*count
        values[i] = 1
        plus = evaluate(values)
        values[i] = -1
        minus = evaluate(values)
        linear.append([(a-b)/2 for a, b in zip(plus, minus)])
        squares.append([(a+b-2*c)/2 for a, b, c in zip(plus, minus, zero)])
    columns = list(linear)
    for i, j in pairs:
        _check_time(deadline)
        if i == j:
            columns.append(squares[i])
        else:
            values = [0]*count
            values[i] = values[j] = 1
            both = evaluate(values)
            columns.append([v-c-linear[i][k]-linear[j][k]-squares[i][k]-squares[j][k]
                            for k, (v, c) in enumerate(zip(both, zero))])
    rows = [list(row) for row in zip(*columns)]
    family = _linear_family(rows, [-v for v in zero], deadline)
    if family is None:
        return []
    base, vectors = family

    def lift(parameters):
        _check_time(deadline)
        return [p+sum((d[i]*value for d, value in zip(vectors, parameters)), A())
                for i, p in enumerate(base)]

    def products(parameters):
        values = lift(parameters)
        return [values[count+k]-values[i]*values[j] for k, (i, j) in enumerate(pairs)]

    if len(vectors) > 1:
        if len(vectors) >= count:
            return None
        parameters = _quadratic_system_parameters(products, len(vectors), deadline)
        if parameters is None:
            return None
        lifts = [lift(values) for values in parameters]
    elif vectors:
        linear = [[p, d] for p, d in zip(base, vectors[0])]
        equations = [_add(linear[count+k], _mul(linear[i], linear[j]), -1)
                     for k, (i, j) in enumerate(pairs)]
        nonzero = [p for p in equations if p]
        if not nonzero:
            raise Unsupported('positive-dimensional rigid assembly closure')
        roots = _roots(min(nonzero, key=len), deadline)
        lifts = [lift([t]) for t in roots]
    else:
        lifts = [base]
    candidates = []
    for lifted in lifts:
        _check_time(deadline)
        values = lifted[:count]
        if any(values[i]*values[j] != lifted[count+k] for k, (i, j) in enumerate(pairs)):
            continue
        if any(evaluate(values)):
            raise ArithmeticError('quadratic lift failed original equations')
        candidates.append(values)
    return candidates


def _quadratic_parameter_candidates(point, directions, kind, deadline):
    """Apply propagated quadratic lifting, then reconstruct original poses."""
    count = len(directions)
    if not count or kind not in ('mixed', 'spatial'):
        return None

    def pose(values):
        _check_time(deadline)
        return [p+sum((d[i]*value for d, value in zip(directions, values)), A())
                for i, p in enumerate(point)]

    def evaluate(values):
        return _closure_values(pose(values), kind)

    values = _quadratic_system_parameters(evaluate, count, deadline)
    return None if values is None else [pose(parameters) for parameters in values]


def _many_parameter_candidates(point, directions, kind, deadline):
    """Exact residual quadratic solve; only UNSAT after blocking proves coverage.

    Parameter vectors inject into the lifted affine family. A positive-
    dimensional set therefore never becomes complete by blocking finitely many
    samples: the finite work/model limit leaves the entire pair explicitly open.
    """
    if kind not in ('mixed', 'spatial'):
        raise Unsupported('multiple-parameter planar assembly is unsupported')
    reduced = _quadratic_parameter_candidates(point, directions, kind, deadline)
    if reduced is not None:
        return reduced
    if len(directions) > 2:
        raise Unsupported('quadratic lift retains more than two residual pose parameters')
    from trivalent_geometry import fixed_points
    from local_exact import qqbar
    z = runtime.load_z3()
    raw = [tuple([p]+[d[i] for d in directions]) for i, p in enumerate(point)]
    exact = fixed_points(dict(enumerate(raw)))
    parameters = [z.Real('rigid_piece_parameter_'+str(i)) for i in range(len(directions))]
    x = [z.simplify(exact[i][0]+sum((exact[i][j+1]*v for j, v in enumerate(parameters)), z.RealVal(0)))
         for i in range(len(point))]
    solver = z.SolverFor('QF_NRA')
    if kind == 'mixed':
        for i in range(2):
            for j in range(i, 2):
                solver.add(sum((x[3*i+k]*x[3*j+k] for k in range(3)), z.RealVal(0)) == int(i == j))
            solver.add(sum((x[3*i+k]*x[8+k] for k in range(3)), z.RealVal(0)) == x[6+i])
        solver.add(sum((x[8+k]*x[8+k] for k in range(3)), z.RealVal(0)) == x[11])
    else:
        for j in range(3):
            for k in range(j, 3):
                solver.add(sum((x[3*i+j]*x[3*i+k] for i in range(3)), z.RealVal(0)) == int(j == k))
            solver.add(sum((x[3*i+j]*x[9+i] for i in range(3)), z.RealVal(0)) == x[12+j])
        solver.add(sum((x[9+i]*x[9+i] for i in range(3)), z.RealVal(0)) == x[15])
    candidates = []
    while True:
        _check_time(deadline)
        if deadline is not None:
            solver.set(timeout=max(1, int(1000*(deadline-monotonic()))))
        verdict = solver.check()
        if verdict == z.unsat:
            return candidates
        if verdict != z.sat:
            reason = solver.reason_unknown()
            if 'timeout' in reason.lower() or 'cancel' in reason.lower():
                raise TimeoutError('exact spatial assembly closure: '+reason)
            raise Unsupported('exact spatial assembly closure: '+reason)
        if len(candidates) >= 64:
            raise Unsupported('assembly residual system exceeds finite model allowance')
        model = solver.model()
        numerals = [model.eval(v, model_completion=True) for v in parameters]
        values = [qqbar(v) for v in numerals]
        candidate = [p+sum((d[i]*v for d, v in zip(directions, values)), A()) for i, p in enumerate(point)]
        if not (_mixed_pose(candidate) if kind == 'mixed' else _full_pose(candidate)):
            raise ArithmeticError('exact assembly residual model fails its equations')
        candidates.append(candidate)
        solver.add(z.Or(*[v != n for v, n in zip(parameters, numerals)]))


def assemble(faces, pointsA, pointsB, deadline=None):
    """Return raw complete placements; completeness is conditional on these pieces.

    The coordinator must enumerate every piece input and apply whole-body
    embedding/kernel admissibility to every returned placement.  This function
    checks metric feasibility, not that global admissibility predicate.
    """
    placements, metadata = [], {}
    try:
        _check_time(deadline)
        labelsA, labelsB = set(pointsA), set(pointsB)
        if labelsA & labelsB:
            raise Unsupported('independent assembly currently requires disjoint labels')
        if set().union(*map(set, faces)) != labelsA | labelsB:
            raise Unsupported('pieces do not cover exactly the body vertices')
        try:
            runtime._check(faces, pointsA)
            runtime._check(faces, pointsB)
        except runtime.Excluded as error:
            return dict(complete=True, placements=[], reason=str(error), metadata=metadata)
        requirements = runtime._req(faces)
        bridges = []
        for (v, w), distances in requirements.items():
            if v in labelsB and w in labelsA:
                v, w = w, v
            if v in labelsA and w in labelsB:
                if any(distance != distances[0] for distance in distances[1:]):
                    return dict(complete=True, placements=[], reason='inconsistent prescribed bridge lengths', metadata=metadata)
                bridges.append((v, w, distances[0]))
        interfaceA = {a for a, _, _ in bridges}
        interfaceB = {b for _, b, _ in bridges}
        originA, basisA, localA, planeA = _frame(pointsA, interfaceA, deadline)
        originB, basisB, localB, planeB = _frame(pointsB, interfaceB, deadline)
        if not planeA and planeB:
            pointsA, pointsB = pointsB, pointsA
            labelsA, labelsB = labelsB, labelsA
            interfaceA, interfaceB = interfaceB, interfaceA
            originA, originB = originB, originA
            basisA, basisB = basisB, basisA
            localA, localB = localB, localA
            planeA, planeB = planeB, planeA
            bridges = [(b, a, distance) for a, b, distance in bridges]
            metadata['reference_piece_swapped'] = True
        planar = planeA and planeB
        kind = 'planar' if planar else 'mixed' if planeA else 'spatial'
        dimensionA, dimensionB = (2 if planeA else 3), (2 if planeB else 3)
        rows, rhs = [], []
        for v, w, distance in bridges:
            _check_time(deadline)
            a, b = localA[v][:dimensionA], localB[w][:dimensionB]
            rows.append([-2*a[i]*b[j] for i in range(dimensionA) for j in range(dimensionB)]
                        +[-2*q for q in a]+[2*q for q in b]+[A(1)])
            rhs.append(distance-_dot(a, a)-_dot(b, b))
        family = _linear_family(rows, rhs, deadline)
        metadata.update(interface_vertices=[len(interfaceA), len(interfaceB)],
                        connecting_equations=len(rows), planar_interface=planar,
                        interface_kind=kind, lifted_variables=len(rows[0]))
        if family is None:
            return dict(complete=True, placements=[], reason='inconsistent connecting distances', metadata=metadata)
        point, directions = family
        metadata['lifted_affine_dimension'] = len(directions)
        if len(directions) > 1:
            candidates = _many_parameter_candidates(point, directions, kind, deadline)
        elif directions:
            if planar:
                polynomial = _closing_polynomial(point, directions[0])
            else:
                polynomials = [p for p in (_mixed_polynomials(point, directions[0])
                               if kind == 'mixed' else _full_polynomials(point, directions[0])) if p]
                if not polynomials:
                    raise Unsupported('identically zero spatial assembly closing equations')
                polynomial = min(polynomials, key=len)
            metadata['closing_degree'] = len(polynomial)-1
            roots = _roots(polynomial, deadline)
            candidates = [[p+q*t for p, q in zip(point, directions[0])] for t in roots]
        else:
            candidates = [point]
        metadata['closing_candidates'] = len(candidates)
        seen = set()
        for candidate in candidates:
            _check_time(deadline)
            poses = (_complete_pose(candidate) if planar else _mixed_pose(candidate)
                     if kind == 'mixed' else _full_pose(candidate))
            for columns, translation in poses:
                _check_time(deadline)
                joined = dict(pointsA)
                for v, local in localB.items():
                    relative = tuple(translation[i]+sum((columns[j][i]*local[j]
                                     for j in range(3)), A()) for i in range(3))
                    joined[v] = tuple(originA[i]+sum((basisA[j][i]*relative[j]
                                      for j in range(3)), A()) for i in range(3))
                try:
                    runtime._check(faces, joined)
                except runtime.Excluded:
                    continue
                key = tuple((v, tuple(x.text() for x in joined[v])) for v in sorted(joined))
                if key not in seen:
                    seen.add(key)
                    placements.append(joined)
        return dict(complete=True, placements=placements, reason=None, metadata=metadata)
    except TimeoutError as error:
        return dict(complete=False, placements=placements, reason=str(error),
                    retryable=True, metadata=metadata)
    except Unsupported as error:
        return dict(complete=False, placements=placements, reason=str(error),
                    retryable=False, metadata=metadata)
