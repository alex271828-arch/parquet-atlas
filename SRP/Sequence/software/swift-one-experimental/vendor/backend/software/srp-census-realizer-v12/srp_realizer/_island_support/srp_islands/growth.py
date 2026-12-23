"""Selected v6 definitions; see ../PROVENANCE.json for the exact source."""
from collections import defaultdict
from itertools import combinations
import time
from srp_realizer._island_support.srp_exact.arithmetic import Undecided, arithmetic_for, scalar_is_implicit, encode_scalar
from srp_realizer._island_support.srp_exact.growth import add_face, boundary_options, finite_vertex, metric_facts
from srp_realizer._island_support.srp_exact.result_contracts import require_complete
from srp_realizer._island_support.srp_exact.visibility import certify_embedding, compact


def _emit(progress, event, **payload):
    if progress is not None:
        progress(event, payload)



def _deadline(deadline):
    if deadline is not None and time.monotonic() >= deadline:
        raise Undecided('Direct island construction time allowance exhausted')



def _vertices(faces, ids):
    return {v for i in ids for v in faces[i]}



def full_vertex_degrees(faces):
    """Degrees in the full polyhedral edge graph, never a face complement."""
    neighbors = defaultdict(set)
    for face in faces:
        for u, v in zip(face, face[1:]+face[:1]):
            neighbors[u].add(v); neighbors[v].add(u)
    return {v: len(adjacent) for v, adjacent in neighbors.items()}



def ordered_starts(faces, allowed_faces, full_degrees=None):
    """White faces containing the lowest-degree full-body vertices first.

    Shared boundary vertices remain eligible. Ownership removes faces only;
    it neither removes their labels nor changes their original degrees.
    """
    degrees = full_vertex_degrees(faces) if full_degrees is None else full_degrees
    allowed = sorted(set(allowed_faces))
    return sorted(allowed, key=lambda i: (min(degrees[v] for v in faces[i]), i))



def interleave_starts(proposals, starts, faces, full_degrees, *, selected=()):
    """Round-robin different starting faces at each full-degree priority.

    The same region/method is emitted only once even when many starting
    faces discover it. Unsuccessful starts retain their later frontiers.
    """
    rows = list(proposals)
    pending = set(range(len(rows)))
    groups = defaultdict(list)
    for starter in starts:
        groups[min(full_degrees[v] for v in faces[starter])].append(starter)
    selected = set(selected)
    def cost(index):
        row=rows[index]
        return (row.get('structural_cost',()),len(row['face_indices']),
                row.get('frontier_radius',0),index)
    round_number=0
    while pending:
        advanced=False
        for degree in sorted(groups):
            available=set(groups[degree])
            while available:
                choices=[]
                for starter in available:
                    matches=[i for i in pending if starter in set(rows[i]['face_indices'])-selected]
                    if matches:
                        index=min(matches,key=cost)
                        choices.append((cost(index),starter,index))
                if not choices:break
                _,starter,index=min(choices)
                available.remove(starter);pending.remove(index);advanced=True
                yield dict(rows[index],starter_face=starter,starter_degree=degree,
                           frontier_round=round_number)
        if not advanced:break
        # Every distinct start gets its turn before returning to a wider
        # frontier of an earlier start, even when that start has lower degree.
        round_number+=1



def _proper_pose(pose, faces, arithmetic, exclusions, stage, progress, target_metrics=None):
    """Return one certified pose or None for a proved embedding exclusion."""
    a = arithmetic_for(pose['points'], arithmetic)
    if target_metrics is not None:
        graph, support = target_metrics
        own = metric_facts(faces, pose['face_indices'])
        points = pose['points']
        checked, deferred = 0, 0
        certificate = None
        for u in sorted(points):
            for v, requirements in graph.get(u, {}).items():
                if v <= u or v not in points:
                    continue
                key = (u, v)
                delta = None
                for wanted in requirements:
                    if key in own:
                        # Both sides here are exact regular-polygon constants.
                        try:
                            matches = a.equal(own[key], wanted)
                        except Undecided:
                            deferred += 1
                            continue
                        actual = own[key]
                    else:
                        if delta is None:
                            vector = a.sub(points[u], points[v])
                            delta = a.dot(vector, vector)
                        actual = delta
                        try:
                            residual = a.linear_combination((1, actual), (-1, wanted))
                            enclosure = a.ball(residual)
                        except Undecided:
                            deferred += 1
                            continue
                        if enclosure > 0 or enclosure < 0:
                            matches = False
                        else:
                            # This optional filter never turns an unresolved
                            # identity into a failure, or blocks finite growth.
                            deferred += 1
                            continue
                    checked += 1
                    if not matches:
                        certificate = dict(status='excluded', check_scope='necessary_target_metric',
                            reason='Two already placed vertices violate a prescribed target-face chord',
                            vertices=[u, v], target_faces=support[key],
                            actual_squared_distance=encode_scalar(actual), required_squared_distance=encode_scalar(wanted),
                            face_ownership_unchanged=True)
                        break
                if certificate is not None: break
            if certificate is not None: break
        if certificate is not None:
            record = dict(branch=pose['id'], stage=stage, certificate=certificate)
            exclusions.append(record)
            _emit(progress, 'branch_excluded', **record)
            return None
        pose = dict(pose, target_chords_checked=checked, target_chords_deferred=deferred)
    if any(scalar_is_implicit(x) for xyz in pose['points'].values() for x in xyz):
        from srp_realizer._island_support.srp_exact.geometry import certify_embedding as interval_embedding
        certificate = interval_embedding(a.points_ball(pose['points']), faces, pose['face_indices'])
        if certificate['status'] == 'unresolved':
            a.refine(precision_bits=2*a.precision)
            certificate = interval_embedding(a.points_ball(pose['points']), faces, pose['face_indices'])
    else:
        certificate = certify_embedding(pose['points'], faces, pose['face_indices'], a)
    if certificate['status'] == 'excluded':
        record = dict(branch=pose['id'], stage=stage, certificate=compact(certificate))
        exclusions.append(record)
        _emit(progress, 'branch_excluded', **record)
        return None
    if certificate['status'] != 'certified':
        raise Undecided('Proper embedding unresolved for branch ' + pose['id'] +
                        ': ' + certificate.get('reason', certificate['status']))
    return dict(pose, geometry=compact(certificate))



def _determined_face(points, faces, ids, arithmetic, allowed_faces=None):
    """Check/add the first prescribed face all of whose vertices are fixed."""
    selected = set(ids)
    for fi, face in enumerate(faces):
        if (fi in selected or (allowed_faces is not None and fi not in allowed_faces)
                or not set(face) <= set(points)):
            continue
        q, failure = add_face(points, faces, fi, face[0], metric_facts(faces, ids), arithmetic)
        return dict(face_indices=sorted(selected | {fi}), poses=[] if q is None else
                    [dict(id='fixed', points=q)], failures=[] if failure is None else [failure],
                    status='finite', complete=True, added_faces=[fi], pivot=face[0],
                    method='already determined prescribed face')
    return None



def grow(faces, face_indices, points, arithmetic=None, progress=None, *,
         pose_id='island', deadline=None, max_poses=None, allowed_faces=None,
         target_metric_pruning=False):
    """Exhaust direct finite stars and already determined target faces.

    Each final pose carries ``blocked_probes``.  ``finite`` describes the
    complete remaining pose bank, NOT a proof that further rigid extensions
    do not exist.  An unfinished probe is explicitly retained, and the caller
    must try an anchored extension or stop with failure.  No pose-count limit
    truncates a successful bank: exceeding one returns ``undecided``.
    """
    faces = [list(face) for face in faces]
    face_indices = sorted(set(face_indices))
    allowed_faces = None if allowed_faces is None else set(allowed_faces) | set(face_indices)
    if set(points) != _vertices(faces, face_indices):
        raise ValueError('A fixed island must realize exactly the vertices of its selected faces')
    arithmetic = arithmetic_for(points, arithmetic)
    target_metrics = None
    if target_metric_pruning:
        from srp_realizer._island_support.srp_relational.finite import metric_graph
        support = {}
        for fi, face in enumerate(faces):
            for u, v in combinations(face, 2):
                support.setdefault(tuple(sorted((u, v))), []).append(fi)
        target_metrics = metric_graph(faces), support
    pending = [dict(id=str(pose_id), face_indices=face_indices, points=points)]
    finished, history, exclusions = [], [], []
    current = pending[0]
    try:
        while pending:
            _deadline(deadline)
            current = pending.pop()
            item = _proper_pose(current, faces, arithmetic, exclusions,
                                'direct growth input embedding', progress, target_metrics)
            if item is None:
                continue
            p, ids = item['points'], item['face_indices']
            a = arithmetic_for(p, arithmetic)
            if len(ids) == len(faces):
                finished.append(dict(item, closed=True, blocked_probes=[]))
                _emit(progress, 'island_closed', branch=item['id'], faces=len(ids), vertices=len(p))
                continue
            probes = []
            try:
                chosen = _determined_face(p, faces, ids, a, allowed_faces)
            except Undecided as error:
                chosen = None
                probes.append(dict(method='already determined prescribed face',
                                   status='undecided', reason=str(error)))
            if chosen is None:
                for option in boundary_options(faces, ids):
                    _deadline(deadline)
                    if allowed_faces is not None and not set(option['missing_faces']) <= allowed_faces:
                        probes.append(dict(vertex=option['vertex'],
                                           missing_faces=option['missing_faces'],
                                           status='outside_allowed_face_set',
                                           reason='The complete star includes faces outside this island search'))
                        continue
                    try:
                        result = finite_vertex(p, faces, ids, option, a)
                    except Undecided as error:
                        probes.append(dict(vertex=option['vertex'],
                                           missing_faces=option['missing_faces'],
                                           status='undecided', reason=str(error)))
                        continue
                    if result['status'] == 'finite':
                        require_complete(result, 'Direct finite island extension')
                        chosen = dict(result, added_faces=option['missing_faces'])
                        break
                    probes.append(dict(vertex=option['vertex'],
                                       missing_faces=option['missing_faces'], status=result['status'],
                                       reason='The direct constructor does not establish a finite continuation'))
            if chosen is None:
                item = dict(item, closed=False, blocked_probes=probes)
                finished.append(item)
                _emit(progress, 'direct_growth_blocked', branch=item['id'], faces=len(ids),
                      vertices=len(p), remaining_faces=len(faces)-len(ids),
                      undecided_probes=sum(q['status'] == 'undecided' for q in probes),
                      probes=probes)
                continue
            require_complete(chosen, 'Chosen direct island extension')
            new_ids = chosen['face_indices']
            accepted = []
            for number, child in enumerate(chosen['poses']):
                pose = dict(id=item['id'] + '/' + str(child.get('id', number)),
                            face_indices=list(new_ids), points=child['points'])
                if set(pose['points']) != _vertices(faces, new_ids):
                    raise ValueError('A finite constructor returned vertices outside its claimed face support')
                kept = _proper_pose(pose, faces, arithmetic, exclusions,
                                    'direct finite extension', progress, target_metrics)
                if kept is not None:
                    accepted.append(kept)
            record = dict(branch=item['id'], pivot=chosen.get('pivot'),
                          method=chosen.get('method', 'finite prescribed vertex star'),
                          added_faces=sorted(set(new_ids)-set(ids)),
                          faces=len(new_ids), vertices=len(_vertices(faces, new_ids)),
                          metric_placements=len(chosen['poses']), surviving_placements=len(accepted),
                          metric_failures=chosen.get('failures', []), skipped_probes=probes)
            history.append(record)
            _emit(progress, 'direct_extension', **record)
            if not accepted:
                _emit(progress, 'branch_excluded', branch=item['id'],
                      stage='complete finite direct extension',
                      reason='Every prescribed extension placement was excluded',
                      added_faces=record['added_faces'], metric_failures=record['metric_failures'])
            pending.extend(reversed(accepted))
            if max_poses is not None and len(pending)+len(finished) > max_poses:
                raise Undecided('Direct island pose allowance exhausted; no partial bank is complete')
    except Undecided as error:
        return dict(status='undecided', exhaustive=False, poses=[], history=history,
                    exclusions=exclusions, reason=str(error), failure_branch=current['id'],
                    face_indices=current['face_indices'])
    return dict(status='finite' if finished else 'empty', exhaustive=True, poses=finished,
                history=history, exclusions=exclusions,
                face_indices=face_indices,
                continuation_required=any(not pose['closed'] for pose in finished))



def grow_pose(faces, pose, *, arithmetic=None, progress=None, allowed_faces=None,
              deadline=None, max_poses=None, target_metric_pruning=False):
    """Grow a pose while retaining its root and construction provenance."""
    result = grow(faces, pose['face_indices'], pose['points'], arithmetic, progress,
                  pose_id=pose.get('id', 'island'), deadline=deadline,
                  max_poses=max_poses, allowed_faces=allowed_faces,
                  target_metric_pruning=target_metric_pruning)
    inherited = {key: value for key, value in pose.items()
                 if key not in ('id', 'face_indices', 'points', 'geometry', 'closed', 'blocked_probes')}
    result['poses'] = [dict(inherited, **child) for child in result['poses']]
    return result

