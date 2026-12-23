"""Exact assembly of labelled rigid components, including collective loops.

The pair solver first linearizes every joining distance in 16 lifted pose
coordinates.  The cluster solver retains all components simultaneously; it
does not assume that pairwise joins are finite.  Exact affine elimination is
followed by a deliberately bounded *small* polynomial calculation.  A size or
time limit is an undecided assembly, never an empty or completed branch.

Each component is an exact local coordinate dictionary with at least three
noncollinear labelled points.  Transformations are proper rotations followed
by translations.  Callers must supply reflected intrinsic banks separately.
"""
from __future__ import annotations

from itertools import combinations
import multiprocessing as mp
import queue
import time

import sympy as S
import z3

from .arithmetic import ExactArithmetic
from .polynomial import ExactZ3, algebraic_value, _real_finiteness, chord_squared
from .finite_system import affine_reduce as _affine_reduce, reduce_system, enumerate_finite


DEFAULT_MAX_VARIABLES = 8
DEFAULT_SECONDS = 15.0


def _points(points):
    answer = {v: tuple(map(S.sympify, p)) for v, p in points.items()}
    if any(len(p) != 3 or any(x.free_symbols or x.has(S.Float) or x.is_real is False
                             for x in p) for p in answer.values()):
        raise ValueError('Component points must be exact real algebraic triples')
    if len(answer) < 3:
        raise ValueError('A rigid component needs three noncollinear labelled points')
    a = ExactArithmetic()
    p = list(answer.values())
    origin = p[0]
    if not any(a.sign(a.dot(c, c)) > 0
               for u, v in combinations(p[1:], 2)
               for c in [a.cross(a.sub(u, origin), a.sub(v, origin))]):
        raise ValueError('Collinear component coordinates have an unobservable rotation')
    return answer


def _clean(expression):
    return S.cancel(S.expand(expression))


def _rotation_equations(rotation):
    return [sum(rotation[k, i]*rotation[k, j] for k in range(3)) - int(i == j)
            for i in range(3) for j in range(i, 3)] + [rotation.det()-1]


def _transform(points, rotation, translation):
    return {v: tuple(rotation*S.Matrix(p)+translation) for v, p in points.items()}


def _pair_system(fixed_points, moving_points, distances, coincidences):
    fixed_points, moving_points = _points(fixed_points), _points(moving_points)
    variables = S.symbols('r0:9 t0:3 u0:3 s', real=True)
    rotation, translation = S.Matrix(3, 3, variables[:9]), S.Matrix(variables[9:12])
    u, scalar = S.Matrix(variables[12:15]), variables[15]
    equations = []
    for fixed_label, moving_label, squared in distances:
        q, p = S.Matrix(fixed_points[fixed_label]), S.Matrix(moving_points[moving_label])
        d2 = S.sympify(squared)
        if d2.has(S.Float) or d2.free_symbols:
            raise ValueError('Joining squared distances must be exact constants')
        equations.append(-2*(q.T*rotation*p)[0] - 2*q.dot(translation) +
                         2*p.dot(u) + scalar - d2 + p.dot(p) + q.dot(q))
    for fixed_label, moving_label in coincidences:
        equations.extend(rotation*S.Matrix(moving_points[moving_label]) + translation -
                         S.Matrix(fixed_points[fixed_label]))
    equations += _rotation_equations(rotation)
    equations += list(u-rotation.T*translation)
    equations += [scalar-translation.dot(translation)]
    return (equations, variables,
            {0: fixed_points, 1: moving_points},
            {0: (S.eye(3), S.zeros(3, 1)), 1: (rotation, translation)},
            dict(method='Exact 16-coordinate distance lift, affine elimination, reduced pose equations',
                 distance_constraints=len(distances), coincidence_constraints=len(coincidences)))


def _cluster_system(components, constraints, anchor):
    components = {k: _points(v) for k, v in components.items()}
    if anchor not in components:
        raise ValueError('The anchor must name a supplied component')
    transforms, placed, variables, equations = {}, {}, [], []
    for i, (key, points) in enumerate(components.items()):
        if key == anchor:
            rotation, translation = S.eye(3), S.zeros(3, 1)
        else:
            vs = S.symbols(f'c{i}_0:12', real=True)
            variables.extend(vs)
            rotation, translation = S.Matrix(3, 3, vs[:9]), S.Matrix(vs[9:])
            equations.extend(_rotation_equations(rotation))
        transforms[key] = (rotation, translation)
        placed[key] = _transform(points, rotation, translation)
    for constraint in constraints:
        ai, av = constraint['a']
        bi, bv = constraint['b']
        p, q = S.Matrix(placed[ai][av]), S.Matrix(placed[bi][bv])
        if constraint['kind'] == 'coincident':
            equations.extend(p-q)
        elif constraint['kind'] == 'distance':
            d2 = S.sympify(constraint['squared'])
            if d2.free_symbols or d2.has(S.Float):
                raise ValueError('Joining squared distances must be exact constants')
            equations.append((p-q).dot(p-q)-d2)
        else:
            raise ValueError('Unknown rigid-component constraint kind')
    return (equations, tuple(variables), components, transforms,
            dict(method='Collective rigid-component pose equations with exact affine reduction',
                 components=len(components), anchor=anchor, joining_constraints=len(constraints)))


def constraints_from_faces(components, faces, face_indices=None):
    """Translate every face chord and every shared label without dropping bridges.

    The component dictionaries must jointly cover all vertices of these faces.
    A face involving three or more components contributes all of its chords.
    """
    owners = {}
    for component, points in components.items():
        for vertex in points:
            owners.setdefault(vertex, []).append(component)
    result = []
    for vertex, choices in owners.items():
        result.extend(dict(kind='coincident', a=(choices[0], vertex), b=(other, vertex))
                      for other in choices[1:])
    seen = set()
    for fi in range(len(faces)) if face_indices is None else face_indices:
        face = faces[fi]
        if any(v not in owners for v in face):
            raise ValueError('A bridging face has an unassigned vertex')
        for i, j in combinations(range(len(face)), 2):
            u, v = face[i], face[j]
            d2 = chord_squared(len(face), j-i)
            key = (frozenset((u, v)), d2)
            if key in seen:
                continue
            seen.add(key)
            result.append(dict(kind='distance', a=(owners[u][0], u),
                               b=(owners[v][0], v), squared=d2))
    return result


def _regular_real_family(generators, variables, translator, conjunction):
    """A real full-row-rank point proves a continuous family, never just complex dimension."""
    if not generators:
        return True
    if len(generators) >= len(variables):
        return False
    jacobian = S.Matrix(generators).jacobian(variables)
    minors = []
    for index, cols in enumerate(combinations(range(len(variables)), len(generators))):
        if index >= 24:
            break
        determinant = _clean(jacobian[:, cols].det())
        if determinant != 0:
            minors.append(translator(determinant) != 0)
    if not minors:
        return False
    solver = z3.SolverFor('QF_NRA')
    solver.add(*translator.constraints, conjunction, z3.Or(*minors))
    return solver.check() == z3.sat


def _solve_system(system, max_variables, report):
    equations, original_variables, components, transforms, proof = system
    proof = dict(proof, original_variables=len(original_variables),
                 original_equations=len(equations), variable_limit=max_variables,
                 rotations='SO(3); caller preserves all labelled intrinsic mirror banks')
    reduction = reduce_system(equations, original_variables,
                              max_variables=max_variables, report=report)
    equations, variables = list(reduction.equations), reduction.variables
    substitutions = reduction.reconstruction
    proof.update(reduced_variables=len(variables), reduced_equations=len(equations),
                 groebner_rounds=reduction.groebner_rounds)
    def finish(status, **extra):
        return dict(status=status, complete=status in ('finite', 'empty'), poses=[], proof=proof, **extra)
    if reduction.inconsistent:
        proof['reason'] = 'Exact affine/polynomial constraints are inconsistent'
        return finish('empty')
    relation = dict(variables=[str(v) for v in variables],
                    equations=[S.sstr(e) for e in equations],
                    original_variable_reconstruction={str(v): S.sstr(e)
                                                      for v, e in substitutions.items()},
                    component_transform_expressions={key: dict(
                        rotation=[[S.sstr(e) for e in rotation.row(i)] for i in range(3)],
                        translation=[S.sstr(e) for e in translation])
                        for key, (rotation, translation) in transforms.items()},
                    scope='Complete implicit relative-placement relation; no sampled motion substituted')
    if reduction.limited:
        proof['reason'] = 'Reduced pose problem exceeds the explicit small-algebra variable limit'
        return finish('undecided', relation=relation)
    arithmetic = ExactArithmetic()
    def pose_from_assignment(assignment, index):
        recovered, placed = {}, {}
        for key, (rotation, translation) in transforms.items():
            r = rotation.applyfunc(lambda e: arithmetic.simplify(e.xreplace(assignment)))
            t = translation.applyfunc(lambda e: arithmetic.simplify(e.xreplace(assignment)))
            recovered[key] = dict(rotation=[list(r.row(i)) for i in range(3)], translation=list(t))
            placed[key] = {v: tuple(arithmetic.simplify(e) for e in r*S.Matrix(p)+t)
                           for v, p in components[key].items()}
        return dict(id=f'P{index:06d}', transforms=recovered, component_points=placed)
    isolated = enumerate_finite(reduction)
    if isolated is not None:
        from .result_contracts import require_complete
        require_complete(isolated, 'Finite pose polynomial enumeration')
        poses = [pose_from_assignment(root, i+1) for i, root in enumerate(isolated['roots'])]
        proof.update(finiteness='Zero-dimensional reduced exact ideal',
                     enumeration=isolated['proof'], solution_count=len(poses),
                     reason='Every real relative placement isolated exactly')
        result = finish('finite' if poses else 'empty')
        result['poses'] = poses
        return result
    basis, finite = reduction.basis, reduction.finite
    zvars = [z3.Real(f'pose_{i}') for i in range(len(variables))]
    translator = ExactZ3(zip(variables, zvars))
    conjunction = z3.And(*[translator(e) == 0 for e in equations])
    solver = z3.SolverFor('QF_NRA')
    solver.add(*translator.constraints, conjunction)
    report('real_existence', variables=len(variables))
    existence = solver.check()
    if existence == z3.unsat:
        proof['reason'] = 'Reduced exact real constraints are UNSAT'
        return finish('empty')
    if existence != z3.sat:
        proof['reason'] = solver.reason_unknown()
        return finish('undecided', relation=relation)
    if not finite:
        report('real_dimension', variables=len(variables))
        if _regular_real_family(equations, variables, translator, conjunction):
            proof['reason'] = 'A real full-row-rank point proves a continuous relative-placement family'
            return finish('nonfinite', relation=relation)
        finite, reason = _real_finiteness(zvars, conjunction, translator.constraints)
        if finite is not True:
            proof['reason'] = reason
            return finish('nonfinite' if finite is False else 'undecided', relation=relation)
        proof['finiteness'] = reason
    else:
        proof['finiteness'] = 'Zero-dimensional reduced exact ideal' if variables else 'All pose coordinates fixed by exact linear algebra'
    poses = []
    arithmetic = ExactArithmetic()
    while True:
        verdict = solver.check()
        if verdict == z3.unsat:
            break
        if verdict != z3.sat:
            proof['reason'] = solver.reason_unknown()
            return finish('undecided', partial_pose_count=len(poses), relation=relation)
        model = solver.model()
        values = [model.eval(v, model_completion=True) for v in zvars]
        root = {v: algebraic_value(x) for v, x in zip(variables, values)}
        assignment = {v: arithmetic.simplify(e.xreplace(root)) for v, e in substitutions.items()}
        poses.append(pose_from_assignment(assignment, len(poses)+1))
        report('pose_isolated', count=len(poses))
        solver.add(z3.Or(*[v != x for v, x in zip(zvars, values)]) if zvars else z3.BoolVal(False))
    proof.update(reason='Every relative placement enumerated; final exact UNSAT', solution_count=len(poses))
    result = finish('finite' if poses else 'empty')
    result['poses'] = poses
    return result


def _work(kind, arguments, max_variables, output):
    started = time.monotonic()
    def report(stage, **values):
        output.put(('progress', dict(stage=stage, **values)))
    try:
        system = _pair_system(*arguments) if kind == 'pair' else _cluster_system(*arguments)
        answer = _solve_system(system, max_variables, report)
    except Exception as error:
        answer = dict(status='undecided', complete=False, poses=[],
                      proof=dict(reason=f'{type(error).__name__}: {error}'))
    answer['elapsed_seconds'] = time.monotonic()-started
    output.put(('result', answer))


def _dispatch(kind, arguments, max_seconds, max_variables, progress):
    if max_variables < 0:
        raise ValueError('The reduced variable limit cannot be negative')
    started = time.monotonic()
    if max_seconds is not None and max_seconds <= 0:
        return dict(status='undecided', complete=False, poses=[], elapsed_seconds=0,
                    proof=dict(reason='Pose-solving allowance exhausted before any branch decision'))
    context = mp.get_context('spawn')
    output = context.Queue()
    process = context.Process(target=_work, args=(kind, arguments, max_variables, output))
    process.start()
    last_progress = None
    try:
        while True:
            remaining = None if max_seconds is None else max_seconds-(time.monotonic()-started)
            if remaining is not None and remaining <= 0:
                raise queue.Empty
            try:
                tag, item = output.get(timeout=1.0 if remaining is None else min(1.0, remaining))
            except queue.Empty:
                if not process.is_alive():
                    return dict(status='undecided', complete=False, poses=[],
                                elapsed_seconds=time.monotonic()-started,
                                proof=dict(reason='Pose worker exited without a mathematical result',
                                           exit_code=process.exitcode, last_progress=last_progress))
                if max_seconds is not None and time.monotonic()-started >= max_seconds:
                    raise
                continue
            if tag == 'progress':
                last_progress = item
                if progress:
                    progress('assembly_pose', **item)
                continue
            process.join(timeout=1)
            return item
    except queue.Empty:
        return dict(status='undecided', complete=False, poses=[],
                    elapsed_seconds=time.monotonic()-started,
                    proof=dict(reason='Pose-solving time allowance expired; no completion or exclusion inferred',
                               max_seconds=max_seconds, last_progress=last_progress))
    finally:
        if process.is_alive():
            process.terminate()
        process.join(timeout=2)
        output.close()


def solve_pair(fixed_points, moving_points, distances=(), coincidences=(), *,
               arithmetic=None, max_seconds=DEFAULT_SECONDS,
               max_variables=DEFAULT_MAX_VARIABLES, progress=None):
    """All proper placements of the moving body relative to fixed coordinates.

    ``distances`` contains (fixed label, moving label, squared distance).
    ``coincidences`` contains (fixed label, moving label).  Returned component
    IDs are 0 for the fixed body and 1 for the moving body.  ``arithmetic`` is
    accepted for integration; exact workers create their own arithmetic state.
    """
    return _dispatch('pair', (fixed_points, moving_points, list(distances), list(coincidences)),
                     max_seconds, max_variables, progress)


def solve_cluster(components, constraints, *, anchor=None, arithmetic=None,
                  max_seconds=DEFAULT_SECONDS, max_variables=DEFAULT_MAX_VARIABLES,
                  progress=None):
    """Solve a whole loop/cluster without requiring any finite pairwise join.

    A constraint is ``{'kind':'distance', 'a':(body,label), 'b':(body,label),
    'squared':exact_value}``, or ``kind='coincident'`` without ``squared``.
    Every body except the anchor moves; no initial pose is used as a constraint.
    """
    if not components:
        raise ValueError('No rigid components supplied')
    anchor = next(iter(components)) if anchor is None else anchor
    return _dispatch('cluster', (components, list(constraints), anchor),
                     max_seconds, max_variables, progress)
