"""Selected v6 definitions; see ../PROVENANCE.json for the exact source."""
from itertools import combinations
import sympy as S
from srp_realizer._island_support.srp_exact.arithmetic import Undecided
from srp_realizer._island_support.srp_exact.circle_circuit import _affine_completion_schedule, _reference_affine_coefficients, _affine_relations
from srp_realizer._island_support.srp_exact.metric_propagation import face_chord_constraints


def original_model(compiled):
    """Exact polynomial equations for every complete reported face.

    A constant-coefficient row reduction changes the generators of the
    equation vector space only. Thus every original equation remains an
    exact linear combination, including those omitted from the square list.
    """
    faces = compiled['full_faces']
    domain = compiled['coefficient_domain']
    variables = list(compiled['variables'])
    points = dict(compiled['points'])
    for record in compiled['recovery']:
        points[record['vertex']] = tuple(record['coordinates'])
        variables.extend(record['coordinates'])
    selected = set(compiled['full_placed_vertices'])
    schedule, represented = _affine_completion_schedule(faces, selected, points)
    if represented != selected:
        raise Undecided('Dependent polygon recovery does not cover the reported face region')
    full_chords = face_chord_constraints(faces)
    full_affine = _affine_relations(faces, selected)
    # A sparse core of (say) an even polygon need not generate the coefficient
    # field of its omitted vertices. Extend the recovery field explicitly;
    # the necessary projection keeps its original selected embedding.
    constants = [row['squared'] for row in full_chords]
    constants += [x for row in full_affine for x in row['coefficients']]
    completion_weights = []
    for record in schedule:
        face = faces[record['face_index']]
        references = record['reference_vertices']
        weights = _reference_affine_coefficients(len(face), tuple(face.index(v) for v in references))
        completion_weights.append(weights)
        constants.extend(x for row in weights for x in row)
    for constant in dict.fromkeys(constants):
        try:
            domain.from_sympy(S.sympify(constant))
        except S.polys.polyerrors.CoercionFailed:
            domain = S.QQ.algebraic_field(*(() if domain.is_QQ else (domain.ext.root,)), constant)
    variables = tuple(variables)
    # Convert primitive constants once and do every subsequent operation in
    # the existing field. Expanding radical expressions before conversion
    # would ask SymPy to rediscover their number field for each new chord.
    cache = {}
    def polynomial(expression):
        expression = S.sympify(expression)
        if expression in cache:
            return cache[expression]
        if expression in variables:
            result = S.Poly(expression, *variables, domain=domain)
        elif expression.is_Add:
            result = sum((polynomial(x) for x in expression.args),
                         S.Poly(0, *variables, domain=domain))
        elif expression.is_Mul:
            result = S.Poly(1, *variables, domain=domain)
            for factor in expression.args:
                result *= polynomial(factor)
        elif expression.is_Pow and expression.exp.is_Integer:
            base = polynomial(expression.base)
            exponent = int(expression.exp)
            if exponent >= 0:
                result = base**exponent
            elif base.total_degree() == 0:
                coefficient = domain.one / base.rep.to_dict().get((0,)*len(variables), domain.zero)
                result = S.Poly.from_dict({(0,)*len(variables): coefficient**(-exponent)},
                                         *variables, domain=domain)
            else:
                raise Undecided('Original coordinate relation contains a variable denominator')
        elif not expression.free_symbols:
            result = S.Poly.from_dict({(0,)*len(variables): domain.from_sympy(expression)},
                                     *variables, domain=domain)
        else:
            raise Undecided('Unsupported original coordinate expression: '+str(expression))
        cache[expression] = result
        return result
    coordinate = {v: tuple(polynomial(x) for x in xyz) for v, xyz in points.items()}
    for record, weights in zip(schedule, completion_weights):
        face = faces[record['face_index']]
        references = record['reference_vertices']
        for vertex in record['new_vertices']:
            coordinate[vertex] = tuple(sum((polynomial(coefficient)*coordinate[v][axis]
                for coefficient, v in zip(weights[face.index(vertex)], references)), polynomial(0))
                                       for axis in range(3))
    equations = []
    for circle in compiled['circles']:
        c, s = circle['variables']
        equations.append(polynomial(circle['basis_u_squared']*c*c + circle['basis_v_squared']*s*s
                         - circle['radius_squared']))
    for row in full_chords:
        u, v = row['vertices']
        equations.append(sum(((coordinate[u][j]-coordinate[v][j])**2 for j in range(3)),
                             polynomial(0))-polynomial(row['squared']))
    for row in full_affine:
        equations.extend(sum((polynomial(k)*coordinate[v][j]
                              for k, v in zip(row['coefficients'], row['vertices'])), polynomial(0))
                         for j in range(3))
    polynomials = [p for p in equations if not p.is_zero]
    # Sparse exact elimination, ordered by the existing low-degree equations.
    pivots = {}
    generators = []
    for polynomial in polynomials:
        row = dict(polynomial.rep.to_dict())
        while row:
            monomial = max(row)
            if monomial not in pivots:
                scale = row[monomial]
                row = {key: value/scale for key, value in row.items()}
                pivots[monomial] = row
                generators.append(S.Poly.from_dict(row, *variables, domain=domain))
                break
            scale = row[monomial]
            for key, value in pivots[monomial].items():
                updated = row.get(key, domain.zero)-scale*value
                if updated:
                    row[key] = updated
                else:
                    row.pop(key, None)
    return dict(variables=variables, equations=tuple(p.as_expr() for p in generators),
                polynomials=tuple(generators),
                points={v: tuple(p.as_expr() for p in xyz) for v, xyz in coordinate.items()},
                coordinate_polynomials=coordinate,
                coefficient_domain=domain, affine_recovery=schedule,
                original_equation_count=len(polynomials),
                equation_span_preserved=True)

