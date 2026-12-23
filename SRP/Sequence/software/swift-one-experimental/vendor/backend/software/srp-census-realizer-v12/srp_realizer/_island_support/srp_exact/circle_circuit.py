"""Compile anchored distance circuits into pole-free circle coordinates.

This is a necessary-equation compiler, not a realization solver.  Every circle
is parameterized globally by two real coordinates and one quadratic equation.
An independent remaining vertex is projected by four-sphere Gram determinants;
these are necessary at *every* rank, but do not prove sphere recoverability.
The original spheres, face relations and rank exceptions accompany the result.
"""
from itertools import combinations, permutations
from functools import lru_cache
from math import comb
import sympy as S

from .arithmetic import ExactArithmetic
from .finite_system import exact_constant_matrix
from .metric_propagation import face_chord_constraints
from .polygon import edge_transverse_coefficients


def _pair(u, v):
    return tuple(sorted((u, v)))


def _other(row, vertex):
    return next(v for v in row['vertices'] if v != vertex)


def _empty(reason, **proof):
    return dict(status='empty', complete=True, poses=[], reason=reason,
                proof=proof, necessary_only=True)


def _unsupported(reason, **details):
    return dict(status='unsupported', reason=reason, details=details,
                necessary_only=True)


def _constant_vector(vector, arithmetic):
    return tuple(arithmetic.simplify(x) for x in vector)


def _shared_normal(circles, fixed, arithmetic):
    """Prefer an anchor-plane normal, when it is transverse to every axis."""
    labels = sorted({v for circle in circles for v in circle['centers']})
    if len(labels) < 3:
        return None
    origin = fixed[labels[0]]
    for u, v in combinations(labels[1:], 2):
        normal = arithmetic.cross(arithmetic.sub(fixed[u], origin),
                                  arithmetic.sub(fixed[v], origin))
        if arithmetic.sign(arithmetic.dot(normal, normal)) <= 0:
            continue
        # Coplanar axes suffice; the distinct circle centers need not be in
        # one plane.  No geometric hypothesis is inferred from topology.
        if all(arithmetic.equal(arithmetic.dot(normal, c['axis']), 0)
               for c in circles):
            return _constant_vector(normal, arithmetic)
    return None


def _affine_relations(faces, selected):
    """Regular-face recurrence, also for a present quartet of an open face."""
    result = []
    for fi, face in enumerate(faces):
        n = len(face)
        if n < 4:
            continue
        coefficient = 1 + 2*S.cos(2*S.pi/n)
        for i in range(n):
            vertices = [face[(i-1) % n], face[i], face[(i+1) % n], face[(i+2) % n]]
            if set(vertices) <= selected:
                result.append(dict(face_index=fi, vertices=vertices,
                                   coefficients=[-S.Integer(1), coefficient,
                                                 -coefficient, S.Integer(1)]))
    return result


@lru_cache(maxsize=256)
def _reference_affine_coefficients(size, references):
    """Barycentric weights in one fixed regular polygon, with no new radicals.

    The edge/transverse frame is an invertible affine image of its Euclidean
    polygon. Any three distinct vertices are noncollinear. All division is
    therefore by constants of that reference polygon, never by a determinant
    of the unknown configuration. Include every reference-polygon coordinate
    in the coefficient field even if the chosen triple lies in a subfield.
    """
    coordinates = edge_transverse_coefficients(size)
    model = exact_constant_matrix([[S.Integer(1),x,y] for x,y in coordinates])
    reference = model.extract(list(references),[0,1,2])
    weights = model.matmul(reference.inv()).to_Matrix()
    return tuple(tuple(weights[i,j] for j in range(3)) for i in range(size))


def _affine_completion_schedule(faces, selected, represented):
    """A topology-only closure schedule; it asserts no metric feasibility."""
    represented = set(represented)
    schedule = []
    while True:
        choices = []
        for fi,face in enumerate(faces):
            present = [v for v in face if v in represented]
            missing = [v for v in face if v in selected and v not in represented]
            if len(present)>=3 and missing:
                choices.append((len(missing),fi,present[:3],missing))
        if not choices:
            break
        _,fi,references,added = min(choices)
        schedule.append(dict(face_index=fi,reference_vertices=references,new_vertices=added))
        represented.update(added)
    return schedule, represented


def cartesian_seed_candidates(faces, fixed_vertices, proposal, *, max_candidates=1):
    """Rank optional one-vertex Cartesian charts using combinatorics alone.

    Every returned choice is a different complete coordinate representation of
    the same selected problem, not a solution-space branch. No extra vertex
    outside the selected circuit is introduced. Scores prefer fewer remaining
    coupled/deficient projected vertices and more affine/chord consequences.
    """
    faces = [list(face) for face in faces]
    fixed = set(fixed_vertices)
    selected = set(proposal['placed_vertices']) | fixed
    target = {v for face in faces for v in face}
    if not selected<=target:
        raise ValueError('Proposed or fixed labels absent from target')
    if max_candidates is not None and max_candidates<0:
        raise ValueError('Negative Cartesian proposal allowance')
    constraints = face_chord_constraints(faces,selected)
    edges = {tuple(row['vertices']) for row in constraints}
    adjacent = {v:{w for edge in edges if v in edge for w in edge if w!=v} for v in selected}
    represented = fixed | {v for v in selected-fixed if len(adjacent[v]&fixed)>=2}
    _,represented = _affine_completion_schedule(faces,selected,represented)
    result = []
    for vertex in sorted(selected-represented):
        schedule,completed = _affine_completion_schedule(faces,selected,represented|{vertex})
        projected = selected-completed
        coupled = sum(set(edge)<=projected for edge in edges)
        deficient = sum(len(adjacent[v]&completed)<3 for v in projected)
        imposed = sum(set(edge)<=completed for edge in edges)
        score = (coupled,deficient,len(projected),-len(completed-represented),-imposed,vertex)
        result.append(dict(cartesian_vertices=[vertex],affine_completion=True,
                           affine_completion_schedule=schedule,score=score,
                           projected_vertices=sorted(projected),necessary_only=True))
    result.sort(key=lambda item:item['score'])
    return result if max_candidates is None else result[:max_candidates]


def compile_circle_circuit(faces, fixed, proposal, arithmetic=None, *,
                           cartesian_vertices=(), affine_completion=False,
                           anchored_cartesian_frame=False):
    """Return exact necessary equations and explicit, unperformed recovery.

    ``proposal['placed_vertices']`` chooses the circuit.  Chords are freshly
    obtained from *all* target faces, including incompletely selected polygons;
    a proposal cannot accidentally omit a diagonal or extra fixed-center fact.

    A compiled result makes no finite-bank, dimension or feasibility claim.
    An ``empty`` result is possible only from an exact necessary-condition
    contradiction before elimination.  An unsupported projection preserves the
    original problem.  Coefficients and ``polynomials`` share one actual exact
    field; ``equations`` and ``points`` use ordinary SymPy expressions.

    Optional Cartesian vertices add unrestricted real xyz coordinates only
    when the vertex has not already received a circle or tangent-point frame.
    Affine completion uses constant regular-polygon coefficients and retains
    all original chords. Both options default off to preserve the old chart.
    The optional anchored Cartesian frame is an invertible fixed affine
    change of variables; it imposes no relation on a promoted vertex.
    """
    faces = [list(face) for face in faces]
    target = {v for face in faces for v in face}
    fixed = {v: tuple(map(S.sympify, xyz)) for v, xyz in fixed.items()}
    if any(len(xyz) != 3 or any(x.free_symbols or x.has(S.Float, S.nan, S.zoo,
                                                    S.oo, -S.oo) for x in xyz)
           for xyz in fixed.values()):
        raise ValueError('Expected exact constant three-dimensional fixed points')
    if not set(fixed) <= target:
        raise ValueError('Fixed labels absent from target')
    selected = set(proposal['placed_vertices']) | set(fixed)
    if not selected <= target:
        raise ValueError('Proposed labels absent from target')
    cartesian_requested = tuple(dict.fromkeys(cartesian_vertices))
    if not set(cartesian_requested) <= selected:
        raise ValueError('Cartesian labels absent from selected circuit')
    a = arithmetic or ExactArithmetic()
    constraints = face_chord_constraints(faces, selected)
    affine = _affine_relations(faces, selected)
    metric = {}
    for row in constraints:
        key = tuple(row['vertices'])
        wanted = S.sympify(row['squared'])
        if key in metric and not a.equal(metric[key], wanted):
            return _empty('Conflicting prescribed face chords', vertices=list(key),
                          squared_lengths=[metric[key], wanted])
        metric.setdefault(key, wanted)
    constant_points = dict(fixed)
    circle_specs = []
    unknown = selected - set(fixed)
    # A tangent two-sphere locus is a known point and may expose other circles.
    # Constant promotion never chooses one branch of a positive-radius circle.
    while True:
        promoted = False
        circle_specs = []
        for vertex in sorted(unknown):
            centers = sorted(v for v in constant_points if _pair(vertex,v) in metric)
            pair = next((p for p in combinations(centers,2)
                         if a.sign(a.dot(a.sub(constant_points[p[1]],constant_points[p[0]]),
                                         a.sub(constant_points[p[1]],constant_points[p[0]]))) > 0),None)
            if pair is None:
                continue
            left,right = pair
            p,q = constant_points[left],constant_points[right]
            axis = a.sub(q,p)
            length_squared = a.dot(axis,axis)
            rleft,rright = metric[_pair(vertex,left)],metric[_pair(vertex,right)]
            fraction = a.divide(rleft-rright+length_squared,2*length_squared)
            center = tuple(a.linear_combination((1,x),(fraction,y)) for x,y in zip(p,axis))
            radius_squared = a.simplify(rleft-fraction*fraction*length_squared)
            sign = a.sign(radius_squared)
            if sign < 0:
                return _empty('Two prescribed spheres have no real intersection',
                              vertex=vertex,centers=list(pair),radius_squared=radius_squared)
            if sign == 0:
                constant_points[vertex] = center
                unknown.remove(vertex)
                promoted = True
                break
            circle_specs.append(dict(vertex=vertex,centers=list(pair),axis=axis,
                                     axis_squared=length_squared,center=center,
                                     radius_squared=radius_squared))
        if not promoted:
            break
    # Every available fixed constraint remains mandatory, including those not
    # used to define a circle or a tangent point.
    for (u,v), wanted in metric.items():
        if {u,v} <= constant_points.keys():
            delta = a.sub(constant_points[u],constant_points[v])
            actual = a.dot(delta,delta)
            if not a.equal(actual,wanted):
                return _empty('Fixed points violate a prescribed face chord',
                              vertices=[u,v],actual_squared=actual,wanted_squared=wanted)
    normal = _shared_normal(circle_specs,constant_points,a)
    variables = tuple(S.symbols(' '.join('circle_%s_%s'%(i,k)
                                for i in range(len(circle_specs)) for k in ('c','s')),real=True)) if circle_specs else ()
    # sympy.symbols returns a tuple for the at-least-two names used here.
    points = dict(constant_points)
    constants = [x for xyz in constant_points.values() for x in xyz]
    constants += list(metric.values())
    constants += [x for row in affine for x in row['coefficients']]
    for i,circle in enumerate(circle_specs):
        axis = circle['axis']
        u = normal
        if u is None:
            for direction in ((1,0,0),(0,1,0),(0,0,1)):
                candidate = a.cross(axis,direction)
                if a.sign(a.dot(candidate,candidate)) > 0:
                    u = _constant_vector(candidate,a)
                    break
        v = _constant_vector(a.cross(axis,u),a)
        alpha,beta = a.dot(u,u),a.dot(v,v)
        c,s = variables[2*i:2*i+2]
        circle.update(basis_u=u,basis_v=v,basis_u_squared=alpha,basis_v_squared=beta,
                      variables=(c,s),basis_kind='shared_anchor_normal' if normal is not None else 'axis_cross_basis')
        # The circle norm establishes these two sphere equations identically.
        # Bind the fact to a copied frame and actual fixed-center coordinates;
        # recovery must not reuse it after changing either the frame or target.
        circle['defining_metric_proof']=dict(
            method='Exact two-sphere subtraction and perpendicular circle basis',
            vertex=circle['vertex'],
            frame={key:(tuple(circle[key]) if key in ('center','basis_u','basis_v') else circle[key])
                   for key in ('center','basis_u','basis_v','basis_u_squared','basis_v_squared','radius_squared')},
            spheres=[dict(center=label,point=tuple(constant_points[label]),
                          squared_radius=metric[_pair(circle['vertex'],label)])
                     for label in circle['centers']])
        points[circle['vertex']] = tuple(S.expand(m+x*c+y*s) for m,x,y in zip(circle['center'],u,v))
        constants += [*circle['center'],*u,*v,alpha,beta,circle['radius_squared']]
    cartesian = [v for v in cartesian_requested if v not in points]
    cartesian_frame = None
    if cartesian and anchored_cartesian_frame and circle_specs:
        frame = circle_specs[0]
        directions = (frame['basis_u'], frame['basis_v'], frame['axis'])
        determinant = a.dot(directions[0], a.cross(directions[1], directions[2]))
        if a.sign(determinant) == 0:
            raise ValueError('The fixed Cartesian frame is singular')
        cartesian_frame = dict(origin=frame['center'], directions=directions,
            determinant=determinant,
            justification='Fixed invertible affine coordinates from a certified positive-radius circle frame')
    for i,vertex in enumerate(cartesian):
        xyz = S.symbols('cartesian_%s_0 cartesian_%s_1 cartesian_%s_2'%(i,i,i),real=True)
        points[vertex] = (tuple(S.expand(cartesian_frame['origin'][j] + sum(
            cartesian_frame['directions'][k][j]*xyz[k] for k in range(3))) for j in range(3))
            if cartesian_frame is not None else xyz)
        variables += xyz
    completion_records = []
    if affine_completion:
        schedule,_ = _affine_completion_schedule(faces,selected,points)
        for record in schedule:
            face = faces[record['face_index']]
            references = record['reference_vertices']
            weights = _reference_affine_coefficients(len(face),tuple(face.index(v) for v in references))
            used = {}
            for vertex in record['new_vertices']:
                coefficients = weights[face.index(vertex)]
                points[vertex] = tuple(S.expand(sum(k*points[v][axis]
                    for k,v in zip(coefficients,references))) for axis in range(3))
                used[vertex] = coefficients
                constants.extend(coefficients)
            completion_records.append(dict(record,coefficients=used,
                configuration_dependent_division=False,
                justification='Constant barycentric coordinates in the prescribed regular polygon; all original chords remain imposed.'))
    represented = set(points)
    projected = selected-represented
    coupled = [list(edge) for edge in metric if set(edge) <= projected]
    if coupled:
        return _unsupported('Projected vertices have mutual distance constraints',
                            projected_vertices=sorted(projected),coupled_pairs=coupled)
    neighbors = {v: sorted(w for w in represented if _pair(v,w) in metric)
                 for v in projected}
    deficient = {v: ws for v,ws in neighbors.items() if len(ws)<3}
    if deficient:
        return _unsupported('A projected vertex has fewer than three represented sphere centers',
                            deficient_vertices=deficient)
    # Use the shared exact field boundary; automatic symbolic extensions must
    # never treat an algebraic coefficient as a transcendental parameter.
    domain = exact_constant_matrix([constants or [S.Integer(0)]],arithmetic=a).domain
    generators = variables or (S.Dummy('constant_polynomial'),)
    polynomial = lambda e:S.Poly(e,*generators,domain=domain)
    circle_coefficients = [(domain.from_sympy(c['radius_squared'])/domain.from_sympy(c['basis_u_squared']),
                            domain.from_sympy(c['basis_v_squared'])/domain.from_sympy(c['basis_u_squared']))
                           for c in circle_specs]

    def reduce_circles(poly):
        # Independent monic norm equations c_i²=delta_i-gamma_i*s_i².
        # A multivariate Poly.rem call would not implement this reduction.
        terms = poly.rep.to_dict()
        for i,(delta,gamma) in enumerate(circle_coefficients):
            reduced = {}
            for powers,coefficient in terms.items():
                power = powers[2*i]//2
                for j in range(power+1):
                    exponent = list(powers)
                    exponent[2*i] %= 2
                    exponent[2*i+1] += 2*j
                    exponent = tuple(exponent)
                    value = coefficient*domain.convert(comb(power,j))*delta**(power-j)*(-gamma)**j
                    reduced[exponent] = reduced.get(exponent,domain.zero)+value
            terms = {powers:coefficient for powers,coefficient in reduced.items() if coefficient}
        return S.Poly.from_dict(terms,*generators,domain=domain)

    coordinate = {v:tuple(polynomial(x) for x in xyz) for v,xyz in points.items()}
    distances = {}
    def distance(u,v):
        key = _pair(u,v)
        if key not in distances:
            distances[key] = reduce_circles(sum(((x-y)**2 for x,y in zip(coordinate[u],coordinate[v])),polynomial(0)))
        return distances[key]
    equations = []
    equation_sources = []
    equation_indices = {}
    seen = set()
    contradiction = []
    def add(poly,source):
        if poly.is_zero:
            return
        if poly.total_degree()==0:
            contradiction.append(poly.as_expr())
            return
        monic = poly.monic()
        key = monic.as_expr()
        if key not in seen:
            seen.add(key);equation_indices[key]=len(equations);equations.append(monic)
            equation_sources.append(dict(polynomial=monic,sources=[]))
        equation_sources[equation_indices[key]]['sources'].append(source)
    for circle in circle_specs:
        c,s = circle['variables']
        add(polynomial(circle['basis_u_squared']*c*c+circle['basis_v_squared']*s*s-circle['radius_squared']),
            dict(kind='circle_norm',vertex=circle['vertex'],frame={key:circle[key] for key in
                 ('center','basis_u','basis_v','basis_u_squared','basis_v_squared','radius_squared')}))
    for (u,v),wanted in metric.items():
        if {u,v} <= represented:
            add(reduce_circles(distance(u,v)-polynomial(wanted)),dict(kind='metric',
                vertices=[u,v],squared=wanted,points={w:tuple(points[w]) for w in (u,v)}))
    recovery = []
    recovery_points = {}
    for i,vertex in enumerate(sorted(projected)):
        recovery_points[vertex] = tuple(S.symbols('recovered_%s_0 recovered_%s_1 recovered_%s_2'%(i,i,i),real=True))
        recovery.append(dict(vertex=vertex,centers=neighbors[vertex],
            spheres=[dict(center=w,squared_radius=metric[_pair(vertex,w)]) for w in neighbors[vertex]],
            coordinates=recovery_points[vertex],rank_exception_required=True,
            obligations=[
                'Recover every real intersection of all original spheres, including tangencies.',
                'Classify affine rank exactly; four-sphere Gram determinants alone do not prove recoverability.',
                'At rank below two, a nonempty sphere intersection can be positive-dimensional; retain it as unresolved/unsupported, never discard it.',
                'Enforce every original face relation and distinctness, then certify the resulting embedding.']))
    gram_closures = []
    for record in recovery:
        vertex = record['vertex']
        for centers in combinations(record['centers'],4):
            gram = []
            substitutions = []
            for i,u in enumerate(centers):
                row = []
                for j,v in enumerate(centers):
                    if i==j:
                        entry = polynomial(metric[_pair(vertex,u)])
                    else:
                        key = _pair(u,v)
                        if key in metric:
                            center_distance = polynomial(metric[key])
                            if i<j:substitutions.append(dict(vertices=list(key),squared=metric[key]))
                        else:
                            center_distance = distance(u,v)
                        entry = (polynomial(metric[_pair(vertex,u)]+metric[_pair(vertex,v)])-center_distance)*S.Rational(1,2)
                    row.append(entry)
                gram.append(row)
            determinant = polynomial(0)
            for order in permutations(range(4)):
                term = polynomial((-1)**sum(order[i]>order[j] for i in range(4) for j in range(i+1,4)))
                for i,j in enumerate(order):
                    term *= gram[i][j]
                determinant += term
            determinant = reduce_circles(determinant)
            add(determinant,dict(kind='gram',closure_index=len(gram_closures),
                                vertex=vertex,centers=list(centers)))
            gram_closures.append(dict(vertex=vertex,centers=list(centers),
                matrix=tuple(tuple(p.as_expr() for p in row) for row in gram),
                polynomial=determinant,substituted_center_distances=substitutions,
                sphere_radii=[metric[_pair(vertex,v)] for v in centers],
                points={v:tuple(points[v]) for v in centers},
                necessary_only=True))
    all_point_expressions = dict(points)
    all_point_expressions.update(recovery_points)
    affine_records = []
    for row in affine:
        expressions = tuple(S.expand(sum(k*all_point_expressions[v][axis]
                                      for v,k in zip(row['vertices'],row['coefficients'])))
                            for axis in range(3))
        needs_recovery = bool(set(row['vertices']) & projected)
        affine_records.append(dict(row,equations=expressions,requires_recovery=needs_recovery))
        if not needs_recovery:
            for expression in expressions:
                add(reduce_circles(polynomial(expression)),dict(kind='affine',
                    vertices=list(row['vertices']),coefficients=list(row['coefficients']),
                    points={v:tuple(points[v]) for v in row['vertices']}))
    if contradiction:
        return _empty('A necessary compiled relation is a nonzero constant',
                      constant_relations=contradiction)
    # Bind inherited facts to both their exact relation and the coordinates
    # actually checked here. Independent list/dict copies prevent a caller
    # editing one constraint from silently changing its recorded proof too.
    proved_constant_chords = [dict(row,vertices=list(row['vertices']),
        points={v:tuple(constant_points[v]) for v in row['vertices']})
        for row in constraints if set(row['vertices'])<=constant_points.keys()]
    proved_constant_face_relations = [dict(row,vertices=list(row['vertices']),
        coefficients=list(row['coefficients']),
        points={v:tuple(constant_points[v]) for v in row['vertices']})
        for row in affine_records if set(row['vertices'])<=constant_points.keys()]
    return dict(status='compiled',necessary_only=True,parameterization_has_no_poles=True,
                variables=variables,equations=tuple(p.as_expr() for p in equations),
                polynomials=tuple(equations),coefficient_domain=domain,
                equation_sources=equation_sources,
                points=points,circles=circle_specs,promoted_vertices=sorted(set(constant_points)-set(fixed)),
                cartesian_vertices=cartesian,cartesian_frame=cartesian_frame,
                affine_completions=completion_records,
                projected_vertices=sorted(projected),recovery=recovery,
                gram_closures=gram_closures,original_constraints=constraints,
                regular_face_relations=affine_records,
                proved_constant_chords=proved_constant_chords,
                proved_constant_face_relations=proved_constant_face_relations,
                placed_vertices=sorted(selected),
                completed_face_indices=[i for i,f in enumerate(faces) if set(f)<=selected],
                obligations=[
                    'This projected polynomial system is only a necessary superset of realizations.',
                    'Solve every real parameter root/component; there is no sampled or projective-infinity omission.',
                    'Recover all projected vertices from every recorded original sphere, treating every rank exception.',
                    'Check all original chords and regular-face relations, target vertex distinction, and embedding.',
                    'No finite bank, exhaustive root count, or rigidity conclusion follows from this compiler.'])
