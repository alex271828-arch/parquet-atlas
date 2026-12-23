"""Selected v6 definitions; see ../PROVENANCE.json for the exact source."""
import math
from srp_realizer._island_support.srp_exact.arithmetic import Undecided
from srp_realizer._island_support.srp_exact.result_contracts import require_complete


def circuit_proposals(faces, ids, points, max_plans=24):
    """Propose complete face regions, allowing shared anchor labels.

    The point planner may look at chords from incomplete target polygons.
    Those hints select a region only. Compilation below re-derives equations
    solely from complete selected faces, so no outside constraint silently
    filters the returned fragment bank.
    """
    from srp_realizer._island_support.srp_exact.metric_propagation import plan_circuits
    selected = set(ids)
    seen = set()
    for proposal in plan_circuits(faces, points, max_plans=max_plans):
        labels = set(proposal['placed_vertices'])
        # A closure chord may live in a polygon that the point planner has
        # not completed. Three vertices determine the prescribed regular
        # polygon affinely. Own its entire face before compiling constraints.
        while True:
            enlarged = labels | {v for face in faces if len(set(face) & labels) >= 3
                                 for v in face}
            if enlarged == labels:
                break
            labels = enlarged
        region = tuple(i for i, face in enumerate(faces) if set(face) <= labels)
        if not selected <= set(region) or not set(region)-selected or region in seen:
            continue
        seen.add(region)
        vertices = sorted({v for i in region for v in faces[i]})
        if not set(vertices)-set(points):
            continue
        yield dict(face_indices=list(region), placed_vertices=vertices,
                   new_vertices=sorted(set(vertices)-set(points)))



def _face_adjacency(faces, allowed):
    """Full-face frontiers; sharing a target edge joins two face neighborhoods."""
    allowed=set(allowed);edges={}
    for i in allowed:
        face=faces[i]
        for u,v in zip(face,face[1:]+face[:1]):
            edges.setdefault(tuple(sorted((u,v))),[]).append(i)
    adjacent={i:set() for i in allowed}
    for incidence in edges.values():
        for i in incidence: adjacent[i].update(set(incidence)-{i})
    return adjacent



def _dependent_candidate(faces, ids, fixed, remaining, emit, attempts):
    """Try the compact dependent constructor before a monolithic relation.

    This is a representation-cost gate, not a rigidity test.  An unsupported
    plan or unfinished parameter cover preserves the candidate for the usual
    circuit solver.  The constructor receives the candidate's full remaining
    allowance; a timeout is not converted to an empty bank.
    """
    from .dependent_construction import compile_construction
    region = list(range(len(faces)))
    if remaining() <= 0:
        return None
    compiled = compile_construction(faces, fixed)
    if compiled['status'] == 'empty' and compiled.get('complete') is True:
        result = dict(compiled, poses=[], face_indices=region,
                      method='Exact dependent-construction metric contradiction')
        require_complete(result, 'Dependent construction contradiction')
        return result
    if compiled['status'] != 'compiled':
        return None
    plan = compiled['selected_plan']
    if (plan['circle']['status'] != 'circle'
            or not plan['covers_proper_metric_placements']
            or not 1 <= plan['lifts'] <= 6
            or len(plan['closing_constraint_ids']) != 1):
        return None
    if remaining() <= 0:
        return None
    from .dependent_solver import solve_plan
    record = dict(method='Dependent one-circle construction', face_indices=region,
                  added_faces=sorted(set(region)-set(ids)),
                  new_vertices=sorted(set(plan['target_vertices'])-set(fixed)),
                  continuous_parameters=1, binary_lifts=plan['lifts'],
                  closure_constraints=1)
    attempts.append(record)
    emit('anchored island attempt', **record)
    allowance = remaining()
    record['allowance_seconds'] = 0 if math.isinf(allowance) else allowance
    try:
        solved = solve_plan(plan, seconds=record['allowance_seconds'],
                            progress=lambda event, payload: emit(event, **payload))
    except Undecided as error:
        record.update(status='unresolved', complete=False, reason=str(error))
        return None
    record.update(status=solved['status'], complete=solved.get('complete', False),
                  reason=solved.get('reason'), seconds=solved.get('seconds'))
    for key in ('processed', 'excluded_cells', 'exclusions', 'isolated_roots',
                'recovered_metric_placements', 'proper_placements'):
        if key in solved:
            record[key] = solved[key]
    if solved['status'] not in ('finite', 'empty') or solved.get('complete') is not True:
        # Inconclusive cells/roots remain explicitly available for diagnosis;
        # the old solver may still finish the same original candidate.
        for key in ('unresolved_cells', 'unresolved_roots'):
            if key in solved:
                record[key] = solved[key]
        if solved.get('complete_parameter_cover'):
            record['complete_parameter_cover'] = True
            record['parameter_coverage'] = solved.get('proof')
        return None
    require_complete(solved, 'Complete dependent construction bank')
    return dict(solved, face_indices=region, attempts=attempts, construction_plan=plan)

