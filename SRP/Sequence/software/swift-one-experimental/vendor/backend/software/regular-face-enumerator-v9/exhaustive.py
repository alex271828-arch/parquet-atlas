"""Finite distance construction or exact reduced full-body enumeration."""
from functools import lru_cache
import json
from math import prod
from pathlib import Path
from time import monotonic

from shared import source_digest
from exact import (ADMISSIBILITY, VerifiedInitialPose, approximate, atomic_json,
                   block_pose, enumerate_exact as finite_engine, face_digest,
                   metric_isolation_block, payload_digest, record_points, same_exact_pose, z)
from universal_exact.geometry import construction, zero
from universal_exact.model import orient, turn
from affine_reduction import ReducedProblem
from exposure_cuts import circuit_inequalities, select_circuits
from radial import classify
from unit_ideal import executable, search as search_unit


@lru_cache(maxsize=8)
def finite_pattern(cycles):
    faces = orient([list(face) for face in cycles])
    build = construction(faces, turn)
    if isinstance(build, dict):
        return True
    return build is not None and prod(1 if zero(step[-1]) else 2 for step in build[1]) <= 4096


def finite_route(data):
    return finite_pattern(tuple(map(tuple, data['faces'])))


def enumerate_exact(data, out_dir, seconds=0, resume=False, positive_defect=False,
                    initial_poses=(), on_pose=None):
    # The calling pipeline holds the writer lock across all stages.
    out = Path(out_dir)
    checkpoint = out/'checkpoint.json'
    prior = json.loads(checkpoint.read_text()) if resume else None
    if ((prior is None and not initial_poses and finite_route(data)) or
            (prior is not None and prior.get('schema') == 'srp-v8-exact-enumeration-1')):
        return finite_engine(data, out, seconds, resume, positive_defect,
                             initial_poses=initial_poses, on_pose=on_pose)
    began = monotonic()
    out.mkdir(parents=True, exist_ok=resume)
    identity = dict(schema='srp-v9-reduced-exact-1', input_sha256=payload_digest(data),
                    source_sha256=source_digest(), positive_defect=positive_defect)
    state = prior if prior is not None else dict(**identity, realizations=[], active_groups=[0],
                                                  checks=[], complete=False, elapsed_seconds=0.)
    if any(state.get(k) != v for k,v in identity.items()):
        raise ValueError('Exact checkpoint input, implementation or scope changed')
    elapsed_before = state['elapsed_seconds']

    def publish(reason, advance=True):
        if advance:
            state['elapsed_seconds'] = elapsed_before+monotonic()-began
        state['complete'] = reason == 'exhausted'
        result = dict(schema=identity['schema'], method='affine_reduction_and_local_winding',
                      reason=reason, global_search_complete=state['complete'],
                      accepted_count=len(state['realizations']), realizations=state['realizations'],
                      cumulative_seconds=state['elapsed_seconds'], checks=state['checks'],
                      independent_certificate_replay=False)
        atomic_json(checkpoint,state)
        atomic_json(out/'result.json',result)
        return result

    if state['complete']:
        return publish('exhausted', advance=False)
    publish('initializing')
    try:
        problem = ReducedProblem(data['faces'], positive_defect)
        atomic_json(out/'reduction.json', problem.reduction)
        if problem.bad_defect is not None or problem.reduction['inconsistent']:
            if initial_poses or state['realizations']:
                raise ArithmeticError('Metric obstruction contradicts a trusted admissible pose')
            state['checks'].append(dict(obstruction=problem.reduction.get('reason','positive defect'),
                                        vertex=problem.bad_defect))
            return publish('exhausted')
        reduction = problem.reduction
        if (not initial_poses and not state['realizations'] and not state.get('unit_attempt') and
                0 < reduction['variables'] <= 16 and len(reduction['chords']) > reduction['variables'] and executable()):
            allowance = min(30., seconds-(monotonic()-began)) if seconds else 30.
            if allowance <= 0:
                return publish('time_limit')
            attempt = 0
            while (out/f'unit-{attempt}').exists():
                attempt += 1
            unit = search_unit(reduction,out/f'unit-{attempt}',allowance)
            state['unit_attempt'] = dict(directory=f'unit-{attempt}', reason=unit['reason'])
            state['checks'].append(dict(method='exact_unit_identity',**state['unit_attempt']))
            if unit['global_search_complete']:
                return publish('exhausted')
            publish('searching')
        groups = problem.geometry
        solver = z.Tactic('qfnra-nlsat').solver()
        solver.add(*problem.metric)
        if 'exposure_circuits' not in state:
            state['exposure_circuits'] = select_circuits(problem.faces)
        plan = state['exposure_circuits']
        solver.add(*circuit_inequalities(problem.oblique,plan,z))
        atomic_json(out/'exposure-circuits.json',plan)
        for index in state['active_groups']:
            solver.add(*groups[index][1])

        def block(record):
            if 'metric_isolation' in record:
                original = metric_isolation_block(problem.original_problem, record)
                if original is not None:
                    solver.add(z.substitute(original, *problem.substitutions))
                    return 'certified_unique_full_metric_box'
            values, constraints = record_points(record)
            points = {v:values[str(v)] for v in problem.points}
            solver.add(*constraints, block_pose(problem, points))
            return 'exact_coordinate_point'

        def key(record):
            kind = 'coordinate_model' if 'coordinate_model' in record else 'coordinates_exact'
            return payload_digest({kind:record[kind]})

        def accept(record, evidence):
            record = dict(record,id=len(state['realizations'])+1)
            record['certificate_file'] = f"pose-{record['id']:06d}.json"
            record['exclusion_method'] = block(record)
            atomic_json(out/record['certificate_file'],evidence)
            state['realizations'].append(record)
            publish('searching')
            if on_pose:
                on_pose(record)

        seen = {key(r) for r in state['realizations']}
        for record in state['realizations']:
            block(record)
        for record in initial_poses:
            if (not isinstance(record, VerifiedInitialPose) or
                    record.faces_digest != face_digest(problem.faces) or
                    record.record_digest != payload_digest(record)):
                raise ValueError('Expected an internally checked seed bound to these faces')
            # The pipeline already certified identity or distinctness of every seed.
            if key(record) not in seen:
                equalities = [same_exact_pose(record,old) for old in state['realizations']]
                if True in equalities or None in equalities:
                    continue
                accept(record, dict(record))
                seen.add(key(record))

        # Iteration rescues the metric solver from inadmissible components by
        # adding necessary complete predicates, each with its own fixed index.
        while True:
            left = seconds-(monotonic()-began)
            if seconds and left <= 0:
                return publish('time_limit')
            solver.set(timeout=max(1,int(left*1000)) if seconds else 0)
            temp = out/'residual.smt2.tmp'
            temp.write_text(solver.to_smt2()); temp.replace(out/'residual.smt2')
            answer = solver.check()
            state['checks'].append(dict(answer=str(answer),active_groups=len(state['active_groups'])))
            if answer == z.unsat:
                return publish('exhausted')
            if answer != z.sat:
                return publish('solver_'+solver.reason_unknown())
            model = solver.model()
            if not all(z.is_true(model.eval(row,model_completion=True)) for row in solver.assertions()):
                raise ArithmeticError('Exact assignment failed an asserted constraint')
            points = {v:[model.eval(x,model_completion=True) for x in row] for v,row in problem.points.items()}
            failure, proof = classify(points,problem.faces)
            if failure is not None:
                if failure in state['active_groups']:
                    raise ArithmeticError('Fixed-pose test disagrees with an asserted geometric predicate')
                solver.add(*groups[failure][1])
                state['active_groups'].append(failure)
                state['checks'].append(dict(learned=groups[failure][0],evidence=proof))
                publish('searching')
                continue
            coords = {str(v):[x.sexpr() for x in row] for v,row in points.items()}
            record = dict(coordinates_exact=coords, admissibility=ADMISSIBILITY,
                          faces_sha256=face_digest(problem.faces), source='reduced exact residual search',
                          coordinates_approx={str(v):list(map(approximate,row)) for v,row in points.items()})
            accept(record,dict(coordinates_exact=coords,geometry=proof))
    except KeyboardInterrupt:
        return publish('interrupted')
