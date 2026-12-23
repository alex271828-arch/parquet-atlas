"""Classify a fully embedded regional pose in the public fixed-label, closed-kernel scope."""
from itertools import combinations


def exact_term(value, arithmetic):
    """Encode a real algebraic DAG as SMT-LIB; only atomic nonradical roots need isolation."""
    import sympy as sp
    from srp_realizer.algebraic import exact_to_z3
    names = {}
    definitions = []
    def visit(e):
        if e in names:
            return names[e]
        if e.is_Rational:
            return exact_to_z3(e).sexpr()
        if e.is_Add or e.is_Mul:
            op = '+' if e.is_Add else '*'
            term = '('+op+' '+' '.join(visit(child) for child in e.args)+')'
        elif e.is_Pow and e.exp.is_Rational and e.exp.q in (1,2):
            exponent = int(e.exp.p)
            if exponent == 0:
                return '1.0'
            if e.exp.q == 2 or exponent < 0:
                sign = arithmetic.sign(e.base)
                if (e.exp.q == 2 and sign < 0) or (exponent < 0 and sign == 0):
                    raise ValueError('Non-real or undefined regional coordinate expression')
            base = visit(e.base)
            if e.exp.q == 2:
                base = f'(^ {base} (/ 1.0 2.0))'
            term = base if abs(exponent)==1 else f'(^ {base} {abs(exponent)})'
            if exponent < 0:
                term = f'(/ 1.0 {term})'
        else:
            term = exact_to_z3(e).sexpr()
        name = f'n{len(definitions)}'
        definitions.append(f'(let (({name} {term})) ')
        names[e] = name
        return name
    result = visit(sp.sympify(value))
    return ''.join(definitions)+result+')'*len(definitions)


def classify_leaf(faces, points, arithmetic, progress=None):
    """Earlier growth proved the embedding. Decide the outward orientation and its closed kernel."""
    from srp_realizer.algebraic import exact_to_z3
    from srp_realizer.congruence import validate_body
    from srp_realizer.kernel import solve_halfspaces

    a = arithmetic
    if set(points) != set().union(*faces):
        raise ValueError('Incomplete regional leaf')
    a.prepare_field(points)
    normals = []
    offsets = []
    volume = 0
    for face in faces:
        anchor = points[face[0]]
        normal = a.cross(a.sub(points[face[1]], anchor), a.sub(points[face[2]], anchor))
        normals.append(normal)
        offsets.append(a.dot(normal, anchor))
        for i in range(1,len(face)-1):
            volume += a.dot(anchor, a.cross(points[face[i]], points[face[i+1]]))
    volume = a.simplify(volume)
    orientation = a.sign(volume)
    if not orientation:
        return dict(status='excluded', reason='zero signed volume',
                    evidence=dict(signed_volume_times_six='0'))

    # solve_halfspaces expects n·center >= b. Positive volume gives exterior normals.
    factor = -orientation
    inward = [tuple(factor*x for x in n) for n in normals]
    bounds = [factor*x for x in offsets]
    kernel = solve_halfspaces(inward, bounds, a, progress)
    if kernel['status'] == 'empty':
        return dict(status='excluded', reason='empty closed visibility kernel',
                    evidence=dict(orientation=orientation,kernel=kernel))
    if kernel['status'] not in ('strict_feasible','weak_only'):
        return dict(status='open', reason='closed visibility kernel unresolved')
    center = kernel['center']
    margins = [a.simplify(a.dot(n,center)-b) for n,b in zip(inward,bounds)]
    if any(a.sign(x) < 0 for x in margins):
        raise ArithmeticError('Regional kernel witness violates an inward halfspace')

    validation = validate_body(faces,points,a,
                               dict(status='certified',proper_embedding=True,all_patch_points_visible=True))
    if validation['status'] != 'certified':
        return dict(status='open',reason='regular-face metrics unresolved')

    def numeral(x):
        # V12 shares algebraic DAG nodes and isolates unfamiliar real roots exactly.
        return exact_to_z3(a.simplify(x)).sexpr()

    labels = sorted(points)
    distances = []
    for u,v in combinations(labels,2):
        difference = a.sub(points[u],points[v])
        distances.append(numeral(a.dot(difference,difference)))
    geometry = dict(method='regional face embedding and exact inward halfspaces',
                    oriented_faces=faces if orientation>0 else [f[::-1] for f in faces],
                    visibility_center=[exact_term(x,a) for x in center],
                    face_margins=[exact_term(x,a) for x in margins],
                    signed_volume_times_six=exact_term(orientation*volume,a),
                    kernel_kind=kernel['status'],kernel_method=kernel['method'],
                    validation=validation,all_vertices_exposed=None)
    body = dict(vertex_order=labels,coordinates_exact=[[exact_term(x,a) for x in points[v]] for v in labels],
                squared_distances_exact=distances,geometry=geometry)
    return dict(status='admissible',body=body,evidence=dict(kernel_kind=kernel['status']))
