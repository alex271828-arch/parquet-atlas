"""Exact finite enumeration of admissible regular-panel spheres with checkpoints."""
import argparse
import fcntl
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
from time import monotonic
from math import prod

from runtime import load_z3

z = load_z3()
from universal_exact.model import Problem, turn, orient
from universal_exact.geometry import geometry, separate, construction, zero, sub, cross, dot


HERE = Path(__file__).resolve().parent
SCHEMA = 'srp-v8-exact-enumeration-1'
ADMISSIBILITY = 'exact_metric_proper_embedding_strict_star_and_exposure'


def atomic_json(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def source_digest():
    digest = hashlib.sha256()
    for path in [Path(__file__), HERE / 'runtime.py', HERE / 'universal_exact/model.py',
                 HERE / 'universal_exact/geometry.py', HERE / 'positive.py',
                 HERE / 'metric_isolation.py']:
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def payload_digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def face_digest(faces):
    return payload_digest(orient(faces))


def metric_variables(problem):
    """Collect every metric/geometric coordinate variable, visiting the DAG once."""
    variables, seen = {}, set()
    todo = list(problem.metric)+[x for row in problem.points.values() for x in row]
    while todo:
        expression = todo.pop()
        identity = expression.get_id()
        if identity in seen:
            continue
        seen.add(identity)
        if z.is_const(expression) and expression.decl().kind() == z.Z3_OP_UNINTERPRETED:
            if expression.sort().kind() != z.Z3_REAL_SORT:
                raise ValueError('Metric isolation supports real variables only')
            variables[identity] = expression
        else:
            todo.extend(expression.children())
    return sorted(variables.values(), key=lambda v: str(v.decl().name()))


def metric_binding(problem):
    if not hasattr(problem, '_v8_metric_binding'):
        variables = metric_variables(problem)
        names = [str(v.decl().name()) for v in variables]
        signature = payload_digest(dict(variables=names, formula=[row.sexpr() for row in problem.metric]))
        problem._v8_metric_binding = variables, signature
    return problem._v8_metric_binding


def metric_isolation_block(problem, record):
    """Use a trusted unique-root certificate only when all bindings match.

    This checks its identity/scope metadata, not the interval proof again.
    Arbitrary JSON proposals never reach this path as accepted records. A
    missing, unfinished or mismatched isolation certificate retains exact-point
    blocking, including for singular roots.
    """
    certificate = record.get('metric_isolation')
    if not isinstance(certificate, dict):
        return None
    proof = certificate.get('uniqueness')
    if (certificate.get('schema') != 'srp-v8-metric-isolation-1' or
            any(certificate.get(key) is not True for key in
                ('unique_root_proved', 'root_contained', 'closed_box')) or
            not isinstance(proof, dict) or proof.get('unique_root_proved') is not True):
        return None
    variables, formula_hash = metric_binding(problem)
    names = [str(v.decl().name()) for v in variables]
    kind = 'coordinate_model' if 'coordinate_model' in record else 'coordinates_exact'
    if (kind not in record or certificate.get('faces_sha256') != face_digest(problem.faces) or
            certificate.get('metric_sha256') != formula_hash or
            certificate.get('pose_sha256') != payload_digest({kind:record[kind]}) or
            certificate.get('variables') != names):
        return None
    bounds = certificate.get('bounds')
    if not isinstance(bounds, dict) or set(bounds) != set(names):
        return None
    outside = []
    try:
        for variable, name in zip(variables, names):
            if not isinstance(bounds[name], (list, tuple)) or len(bounds[name]) != 2:
                return None
            low, high = map(Fraction, bounds[name])
            if low >= high:
                return None
            outside.extend([variable < z.RealVal(str(low)), variable > z.RealVal(str(high))])
    except (TypeError, ValueError, ZeroDivisionError):
        return None
    return z.Or(*outside) if outside else None


class VerifiedInitialPose(dict):
    """Internal capability for a freshly certified or trusted checkpoint body.

    JSON input cannot carry this Python type. The pipeline may restore it only
    after checking its checkpoint's input, source, and scope hashes, or from
    the result of the certifier worker it has just launched. This deliberately
    avoids replaying positive certificates during ordinary enumeration.
    """


def verified_initial_pose(faces, record):
    """Adopt an already verified internal result; this does not verify JSON.

    Do not expose this factory to arbitrary imported user records. Untrusted
    exact-numeral proposals go through enumerate_exact's usual validation.
    """
    digest = face_digest(faces)
    if record.get('faces_sha256', digest) != digest:
        raise ValueError('Certified initial pose has a different face pattern')
    if not (record.get('admissibility') == ADMISSIBILITY or
            (record.get('positive_certified') is True and
             record.get('metric_existence_proved') is True and
             record.get('geometry', {}).get('geometry_certified') is True)):
        raise ValueError('Internal initial pose has not been certified admissible')
    if not ('coordinates_exact' in record or 'coordinate_model' in record):
        raise ValueError('Certified pose has no exact coordinate representation')
    token = VerifiedInitialPose(json.loads(json.dumps(record)))
    token.faces_digest = digest
    token.record_digest = payload_digest(token)
    return token


def coordinate_model_points(model):
    """Return exact coordinate expressions and uniquely fixing constraints.

    The generator and two positive square roots are shared by every coordinate.
    This avoids normalizing 126 large minimal polynomials for a C41 body.
    """
    if model.get('schema') != 'srp-v8-algebraic-coordinate-model-1':
        raise ValueError('Unrecognized exact coordinate model')
    import sympy as sp
    alpha, height, determinant = [z.FreshReal(prefix) for prefix in ('pose_alpha', 'pose_h', 'pose_d')]

    def rational(value):
        q = Fraction(value)
        return sp.Rational(q.numerator, q.denominator)

    def polynomial(coefficients):
        if not coefficients:
            raise ValueError('Empty polynomial coefficients')
        value = z.RealVal(0)
        for q in reversed(coefficients):
            value = value*alpha + z.RealVal(str(rational(q)))
        return value

    variable = sp.Symbol('t')
    p = sp.Poly(sum(rational(q)*variable**i for i,q in enumerate(model['field_polynomial'])), variable)
    low, high = map(rational, model['field_interval'])
    if low > high or p.degree() < 1:
        raise ValueError('Invalid generator polynomial or isolator')
    constraints = [polynomial(model['field_polynomial']) == 0]
    if low == high:
        if p.eval(low) != 0:
            raise ValueError('Rational generator is not a root')
        constraints.append(alpha == z.RealVal(str(low)))
    else:
        if p.eval(low) == 0 or p.eval(high) == 0 or p.count_roots(low, high) != 1:
            raise ValueError('Generator interval does not isolate one real root')
        constraints.extend([alpha > z.RealVal(str(low)), alpha < z.RealVal(str(high))])
    constraints.extend([height > 0, determinant > 0,
                        height*height == polynomial(model['height_squared_coefficients']),
                        determinant*determinant == polynomial(model['frame_determinant_coefficients'])])
    points = {}
    for label, row in model['coordinate_numerators'].items():
        if len(row) != 3:
            raise ValueError('Expected three coordinate numerator polynomials')
        x, y, zz = map(polynomial, row)
        points[label] = [x, y/height, zz/(determinant*height)]
    return points, constraints


def record_points(record):
    if 'coordinate_model' in record:
        return coordinate_model_points(record['coordinate_model'])
    coordinates = record['coordinates_exact']
    if any(len(row) != 3 for row in coordinates.values()):
        raise ValueError('Expected three exact coordinates per vertex')
    return {v: list(map(algebraic_value, row)) for v,row in coordinates.items()}, []


def same_exact_pose(first, second, seconds=2):
    """Decide equality of canonical exact poses; None means the budget expired."""
    if ('coordinate_model' in first and 'coordinate_model' in second and
            first['coordinate_model'] == second['coordinate_model']):
        return True
    if ('coordinates_exact' in first and 'coordinates_exact' in second and
            first['coordinates_exact'] == second['coordinates_exact']):
        return True
    a, constraints_a = record_points(first)
    b, constraints_b = record_points(second)
    if a.keys() != b.keys():
        return False
    difference = z.Or(*[x != y for label in a for x,y in zip(a[label],b[label])])
    if not constraints_a and not constraints_b:
        return z.is_false(z.simplify(difference))
    solver = z.Tactic('qfnra-nlsat').solver()
    solver.add(*constraints_a, *constraints_b, difference)
    solver.set(timeout=max(1, int(1000*seconds)) if seconds else 0)
    answer = solver.check()
    return True if answer == z.unsat else False if answer == z.sat else None


def algebraic_value(expression):
    """Restore the exact SMT algebraic numeral, including its real-root index."""
    value = z.Real('restore_value')
    row = z.parse_smt2_string(f'(assert (= restore_value {expression}))',
                             decls={'restore_value': value})
    result = z.simplify(row[0].arg(1))
    if not (z.is_rational_value(result) or z.is_algebraic_value(result)):
        raise ValueError('A saved coordinate is not an exact real algebraic numeral')
    return result


def concrete_points(problem, coordinates):
    if set(coordinates) != {str(v) for v in problem.points}:
        raise ValueError('Saved pose has different vertex labels')
    points = {}
    for label in problem.points:
        row = coordinates[str(label)]
        if len(row) != 3:
            raise ValueError('Saved pose has an invalid coordinate row')
        points[label] = [algebraic_value(x) for x in row]
    return points


def block_pose(problem, points):
    # Block all auxiliary witness choices for this single geometric placement.
    return z.Or(*[coordinate != value for label, row in problem.points.items()
                  for coordinate, value in zip(row, points[label])])


def same_pose(problem, points, record):
    if 'coordinate_model' in record:
        current = {'coordinates_exact': {str(v): [x.sexpr() for x in row] for v,row in points.items()}}
        return same_exact_pose(current, record)
    previous = concrete_points(problem, record['coordinates_exact'])
    return all(z.is_true(z.simplify(a == b)) for v in points
               for a, b in zip(points[v], previous[v]))


def finite_point(anchor, plan, word):
    points = anchor.copy()
    for v, a, b, c, l, m, h in plan:
        u, w = sub(points[b], points[a]), sub(points[c], points[a])
        if not zero(h):
            if word & 1:
                h = -h
            word >>= 1
        points[v] = [z.simplify(x+l*q+m*r+h*n)
                     for x, q, r, n in zip(points[a], u, w, cross(u, w))]
    return points


def approximate(value):
    rational = value.approx(24) if z.is_algebraic_value(value) else value
    return float(rational.as_fraction())


def outcome(state, reason):
    complete = reason == 'exhausted'
    return dict(schema=SCHEMA, status='complete' if complete else 'incomplete',
                result=('enumeration_complete' if state['realizations'] else 'absence')
                if complete else 'unresolved', global_search_complete=complete,
                existence_decided=bool(state['realizations']) or complete,
                accepted_count=len(state['realizations']), realizations=state['realizations'],
                candidate_id=state.get('candidate_id'), reason=reason,
                equivalence='fixed vertex labels, modulo all Euclidean isometries including reflection',
                positive_defect_required=state['positive_defect'], solver=state['solver'],
                independent_certificate_replay=False, independent_verification='not_requested',
                classification_status='provisional', checks=state['checks'],
                cumulative_seconds=state['elapsed_seconds'])


def enumerate_exact(data, out_dir, seconds=0, resume=False, positive_defect=False,
                    max_new_poses=0, initial_poses=(), direct=False, on_pose=None):
    """Enumerate with one writer per checkpoint directory."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=resume)
    with (out / '.writer.lock').open('a') as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError('This exact enumeration directory already has an active writer') from error
        return _enumerate_exact(data, out, seconds, resume, positive_defect,
                                max_new_poses, initial_poses, direct, on_pose)


def _enumerate_exact(data, out_dir, seconds=0, resume=False, positive_defect=False,
                     max_new_poses=0, initial_poses=(), direct=False, on_pose=None):
    """Exhaust a finite admissible realization set, retaining every unfinished query.

    The exact real decision procedure also accepts singular metric roots. Finite
    enumeration assumes finitely many admissible placements after the anchor
    gauge. A flexible positive-dimensional family may continue yielding poses.
    The time allowance is soft across encoding and fixed-pose geometry checks.
    """
    if not math.isfinite(seconds) or seconds < 0 or max_new_poses < 0:
        raise ValueError('Expected nonnegative finite limits')
    started = monotonic()
    out = Path(out_dir)
    encoded = json.dumps(data, sort_keys=True, separators=(',', ':')).encode()
    input_hash = hashlib.sha256(encoded).hexdigest()
    checkpoint = out / 'checkpoint.json'
    if resume:
        state = json.loads(checkpoint.read_text())
        if (state['schema'] != SCHEMA or state['input_sha256'] != input_hash or
                state['source_sha256'] != source_digest() or
                state['positive_defect'] != positive_defect or state['direct'] != direct):
            raise ValueError('Checkpoint input, implementation, or scope changed')
        if state['complete']:
            result = outcome(state, 'exhausted')
            if not (out / 'result.json').exists() or json.loads((out / 'result.json').read_text()) != result:
                atomic_json(out / 'result.json', result)
            return result
    else:
        atomic_json(out / 'input.json', data)
        state = dict(schema=SCHEMA, input_sha256=input_hash, source_sha256=source_digest(),
                     candidate_id=data.get('candidate_id'), positive_defect=positive_defect,
                     direct=direct, finite_word=0,
                     solver='Z3 ' + z.get_version_string(), active_geometry=[],
                     realizations=[], checks=[], elapsed_seconds=0., complete=False)
        atomic_json(checkpoint, state)
        atomic_json(out / 'result.json', outcome(state, 'initializing'))
    previous_elapsed = state['elapsed_seconds']

    def commit(reason):
        state['elapsed_seconds'] = previous_elapsed + monotonic() - started
        state['complete'] = reason == 'exhausted'
        atomic_json(checkpoint, state)
        result = outcome(state, reason)
        atomic_json(out / 'result.json', result)
        return result

    problem = Problem(data['faces'], positive_defect)
    solver = z.Tactic('qfnra-nlsat').solver()
    solver.add(*problem.metric)
    complete_query = z.Tactic('qfnra-nlsat').solver()
    complete_query.add(*problem.metric)
    for _, rows in problem.geometry:
        complete_query.add(*rows)
    (out / 'problem.smt2').write_text(complete_query.to_smt2())
    del complete_query
    active = set(state['active_geometry'])
    if any(i < 0 or i >= len(problem.geometry) for i in active):
        raise ValueError('Invalid learned geometric group in checkpoint')
    for i in active:
        solver.add(*problem.geometry[i][1])
    def add_record_block(record):
        outside = metric_isolation_block(problem, record)
        if outside is not None:
            solver.add(outside)
            record['exclusion_method'] = 'certified_unique_full_metric_box'
            return
        saved, constants = record_points(record)
        if saved.keys() != {str(v) for v in problem.points}:
            raise ValueError('Saved pose has different vertex labels')
        points = {v: saved[str(v)] for v in problem.points}
        solver.add(*constants, block_pose(problem, points))
        record['exclusion_method'] = 'exact_coordinate_point'

    for record in state['realizations']:
        add_record_block(record)
    accepted_at_start = len(state['realizations'])

    def accept(points, witnesses, source):
        number = len(state['realizations']) + 1
        coordinates = {str(v): [x.sexpr() for x in row] for v, row in points.items()}
        record = dict(id=number, coordinates_exact=coordinates,
                      coordinates_approx={str(v): [approximate(x) for x in row]
                                          for v, row in points.items()},
                      certificate_file=f'pose-{number:06d}.json', source=source,
                      admissibility=ADMISSIBILITY, faces_sha256=face_digest(data['faces']))
        atomic_json(out / record['certificate_file'], dict(coordinates_exact=coordinates,
                    witnesses=witnesses, method='exact algebraic signs and linear separation'))
        state['realizations'].append(record)
        solver.add(block_pose(problem, points))
        commit('searching')
        if on_pose is not None:
            on_pose(record)

    try:
        if problem.bad_defect is not None:
            state['checks'].append(dict(method='positive_defect', vertex=problem.bad_defect,
                                        defect=str(problem.defects[problem.bad_defect])))
            return commit('exhausted')
        for initial in initial_poses:
            if isinstance(initial, VerifiedInitialPose):
                if initial.faces_digest != face_digest(data['faces']) or initial.record_digest != payload_digest(initial):
                    raise ValueError('Verified pose token was changed or belongs to another face pattern')
                equalities = [same_exact_pose(initial, old) for old in state['realizations']]
                if True in equalities:
                    continue
                if None in equalities:
                    state['checks'].append(dict(query='initial_pose_equality', answer='unknown',
                                                action='deferred; residual search still covers this pose'))
                    commit('searching')
                    continue
                number = len(state['realizations'])+1
                record = {key: initial[key] for key in
                          ('coordinates_exact', 'coordinate_model', 'coordinates_approx', 'metric_isolation')
                          if key in initial}
                record.update(id=number, certificate_file=f'pose-{number:06d}.json',
                              source='previously certified internal positive result',
                              faces_sha256=initial.faces_digest, admissibility=ADMISSIBILITY)
                # Save the positive certificate before changing the enumeration state.
                atomic_json(out / record['certificate_file'], dict(initial))
                add_record_block(record)
                state['realizations'].append(record)
                commit('searching')
                if on_pose is not None:
                    on_pose(record)
                if max_new_poses and len(state['realizations'])-accepted_at_start >= max_new_poses:
                    return commit('pose_limit')
                continue
            if 'coordinate_model' in initial:
                raise ValueError('A compact coordinate model must come from the trusted live certifier or checkpoint')
            points = concrete_points(problem, initial.get('coordinates_exact', initial))
            equalities = [same_pose(problem, points, old) for old in state['realizations']]
            if True in equalities:
                continue
            if None in equalities:
                state['checks'].append(dict(query='initial_pose_equality', answer='unknown',
                                            action='deferred; residual search still covers this pose'))
                commit('searching')
                continue
            remaining = seconds - (monotonic() - started)
            if seconds and remaining <= 0:
                return commit('time_limit')
            check = z.Tactic('qfnra-nlsat').solver()
            check.add(*problem.metric, z.Not(block_pose(problem, points)))
            check.set(timeout=max(1, int(1000*remaining)) if seconds else 0)
            answer = check.check()
            if answer != z.sat:
                state['checks'].append(dict(query='initial_pose_metric', answer=str(answer)))
                if answer == z.unknown:
                    return commit('initial_pose_' + check.reason_unknown())
                continue
            if any(not z.is_true(check.model().eval(row, model_completion=True))
                   for row in check.assertions()):
                raise ArithmeticError('Initial pose exact model fails its constraints')
            witnesses = {}
            for name, rows in geometry(points, problem.faces):
                admissible, witness = separate(rows)
                if not admissible:
                    state['checks'].append(dict(query='initial_pose_geometry', answer='inadmissible',
                                                group=name, dependence=witness))
                    break
                witnesses[name] = witness
            else:
                accept(points, witnesses, 'supplied exact proposal')
                if max_new_poses and len(state['realizations']) - accepted_at_start >= max_new_poses:
                    return commit('pose_limit')
        if not direct and not any('coordinate_model' in record for record in state['realizations']):
            finite = construction(problem.faces, turn)
            if isinstance(finite, dict):
                if state['realizations']:
                    raise ArithmeticError('Finite metric obstruction contradicts an accepted body')
                state['checks'].append(dict(method='finite_chord', obstruction=finite))
                return commit('exhausted')
            if finite is not None:
                anchor, plan, lengths = finite
                size = prod(1 if zero(op[-1]) else 2 for op in plan)
                if size <= 4096:
                    for word in range(state['finite_word'], size):
                        if seconds and monotonic()-started >= seconds:
                            return commit('time_limit')
                        points = finite_point(anchor, plan, word)
                        fail = next(((a, b) for (a, b), q in lengths.items()
                                     if not zero(dot(sub(points[a], points[b]),
                                                     sub(points[a], points[b]))-q)), None)
                        if fail:
                            state['checks'].append(dict(method='finite_chord', word=word, failed_chord=fail))
                            state['finite_word'] = word+1
                            commit('searching')
                            continue
                        witnesses = {}
                        for name, rows in geometry(points, problem.faces):
                            admissible, witness = separate(rows)
                            if not admissible:
                                state['checks'].append(dict(method='finite_chord', word=word,
                                                            failed_group=name, dependence=witness))
                                break
                            witnesses[name] = witness
                        else:
                            if not any(same_pose(problem, points, old) for old in state['realizations']):
                                accept(points, witnesses, 'finite complete chord construction')
                                state['finite_word'] = word+1
                                if max_new_poses and len(state['realizations'])-accepted_at_start >= max_new_poses:
                                    return commit('pose_limit')
                        state['finite_word'] = word+1
                        commit('searching')
                    return commit('exhausted')
        while True:
            remaining = seconds - (monotonic() - started)
            if seconds and remaining <= 0:
                return commit('time_limit')
            solver.set(timeout=max(1, int(1000*remaining)) if seconds else 0)
            temporary = out / 'residual.smt2.tmp'
            temporary.write_text(solver.to_smt2())
            temporary.replace(out / 'residual.smt2')
            answer = solver.check()
            state['checks'].append(dict(answer=str(answer), active_geometry=len(active)))
            if answer == z.unsat:
                return commit('exhausted')
            if answer != z.sat:
                return commit('solver_' + solver.reason_unknown())
            model = solver.model()
            if any(not z.is_true(model.eval(row, model_completion=True))
                   for row in solver.assertions()):
                raise ArithmeticError('Exact model fails an asserted equation or inequality')
            points = {v: [model.eval(t, model_completion=True) for t in row]
                      for v, row in problem.points.items()}
            witnesses = {}
            failed = False
            for index, (name, rows) in enumerate(geometry(points, problem.faces)):
                admissible, witness = separate(rows)
                if admissible:
                    witnesses[name] = witness
                    continue
                if index in active:
                    raise ArithmeticError('Learned geometry disagrees with exact fixed-pose test')
                state['checks'].append(dict(answer='inadmissible', geometric_group=name,
                                            dependence=witness))
                active.add(index)
                state['active_geometry'] = sorted(active)
                solver.add(*problem.geometry[index][1])
                commit('searching')
                failed = True
                break
            if failed:
                continue
            accept(points, witnesses, 'exact residual search')
            if max_new_poses and len(state['realizations']) - accepted_at_start >= max_new_poses:
                return commit('pose_limit')
    except KeyboardInterrupt:
        return commit('interrupted')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--seconds', type=float, default=0)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--positive-defect', action='store_true')
    parser.add_argument('--max-new-poses', type=int, default=0)
    parser.add_argument('--direct', action='store_true')
    args = parser.parse_args()
    result = enumerate_exact(json.loads(args.input.read_text()), args.output, args.seconds,
                             args.resume, args.positive_defect, args.max_new_poses, direct=args.direct)
    print(result['result'], result['accepted_count'], 'admissible labeled shapes', flush=True)
    return 0 if result['global_search_complete'] else 3


if __name__ == '__main__':
    raise SystemExit(main())
