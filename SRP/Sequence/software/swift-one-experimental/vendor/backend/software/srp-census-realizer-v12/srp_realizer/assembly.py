"""Exhaustive assembly of independently realized, labelled rigid components.

An unsuccessful choice of a join is never an exclusion. Pairwise flexible
relations remain in the constraint graph while larger clusters are tried.
Only a completely enumerated finite join is contracted. Limits stop the
required assembly with its exact input, rather than returning a partial bank.
"""
from collections import Counter
from itertools import combinations
import time

from .arithmetic import ExactArithmetic, Undecided, chord_squared, encode_points
from .result_contracts import require_complete


def degree_profile(faces):
    from .components import valence_profile
    result = valence_profile(faces)
    result['vertex_degrees'] = {str(k):v for k,v in result['vertex_degrees'].items()}
    result['degree_counts'] = {str(k):v for k,v in result['degree_counts'].items()}
    return result


def constraints_for(faces, components, arithmetic):
    """All face chords, plus equality of copies of a shared target vertex."""
    owners = {}
    for cid, points in components.items():
        for v in points:
            owners.setdefault(v, []).append(cid)
    constraints, seen = [], {}
    for v, ids in owners.items():
        for cid in ids[1:]:
            constraints.append(dict(kind='coincident', a=(ids[0], v), b=(cid, v)))
    for fi, face in enumerate(faces):
        for i, j in combinations(range(len(face)), 2):
            u, v = face[i], face[j]
            if u not in owners or v not in owners:
                continue
            wanted = chord_squared(len(face), j-i)
            pair = tuple(sorted((u, v)))
            if pair in seen:
                if not arithmetic.equal(wanted, seen[pair]):
                    return [], dict(reason='Incompatible prescribed face chords', vertices=pair)
                continue
            seen[pair] = wanted
            left, right = owners[u][0], owners[v][0]
            if left == right:
                delta = arithmetic.sub(components[left][u], components[right][v])
                if not arithmetic.equal(arithmetic.dot(delta, delta), wanted):
                    return [], dict(reason='A rigid component contradicts a target face',
                                    face=fi, vertices=pair)
            else:
                constraints.append(dict(kind='distance', a=(left, u), b=(right, v),
                                        squared=wanted))
    return constraints, None


def _connected(chosen, constraints):
    chosen = set(chosen)
    reached = {min(chosen)}
    while True:
        old = set(reached)
        for c in constraints:
            a, b = c['a'][0], c['b'][0]
            if a in chosen and b in chosen and ({a, b} & reached):
                reached.update((a, b))
        if old == reached:
            return reached == chosen


def _merge(points_by_component, chosen, pose, arithmetic, anchor):
    keep = anchor if anchor in chosen else min(chosen)
    merged = {}
    for cid in chosen:
        for vertex, xyz in pose['component_points'][cid].items():
            if vertex in merged and not all(arithmetic.equal(x, y)
                                           for x, y in zip(merged[vertex], xyz)):
                raise ArithmeticError('Exact assembly join violated a shared vertex')
            merged[vertex] = tuple(xyz)
    answer = {cid: p for cid, p in points_by_component.items() if cid not in chosen}
    answer[keep] = merged
    return answer


def assemble(faces, components, *, anchor=0, arithmetic=None, progress=None,
             max_seconds=None, max_variables=8, max_cluster=4,
             max_join_attempts=16, regional_growth=True, attempt_ledger=None):
    """Assemble one intrinsic shape choice per component, preserving all joins.

    Many components can be handled by repeated small contractions. If no
    small contraction is available, the entire residual graph is offered to
    the reduced solver, which enforces its variable limit before elimination.
    ``regional_growth`` controls optional regional saturation after a merge;
    disabling it still preserves every directly saturated rigid piece.
    ``attempt_ledger`` optionally shares unsuccessful exact join attempts with
    another coverage strategy on the same parent; it never excludes a branch.
    """
    from .assembly_pose import solve_pair, solve_cluster
    from .regular_docking import try_pair
    from .trapezoid_docking import try_pair as try_trapezoid
    from .regular_interfaces import recognize, triangle_obstruction
    from .components import grow_piece
    from .assembly_attempts import join_key, recalled, remember
    a = arithmetic or ExactArithmetic()
    if max_join_attempts < 1:
        raise ValueError('At least one assembly strategy attempt is required')
    began = time.monotonic()
    trials = []
    counters = Counter()
    root_fixed = components[anchor]

    def emit(event, payload=None, **kw):
        if progress:
            progress(event, dict(payload or {}, **kw))

    def allowance(required=False):
        if max_seconds is None:
            return None if required else 300.0
        available = max(0.0, max_seconds-(time.monotonic()-began))
        return available if required else min(300.0, available)

    def visit(current, *, terminal_metrics_proved=False):
        if max_seconds is not None and time.monotonic()-began >= max_seconds:
            return dict(status='undecided', reason='Component assembly time allowance exhausted')
        ids = sorted(current)
        # A completed contraction of the entire residual graph has already
        # enforced every joining chord/coincidence; its proper isometries
        # preserve the validated internal metrics. Do not re-prove all of
        # those identities on larger radical coordinates. A one-component
        # INPUT still requires the compiler's metric validation.
        if len(current) == 1 and terminal_metrics_proved:
            constraints, contradiction = [], None
        else:
            constraints, contradiction = constraints_for(faces, current, a)
        if contradiction:
            return dict(status='empty', poses=[], proof=contradiction)
        if len(current) == 1:
            points = current[anchor]
            if set(points) != {v for f in faces for v in f}:
                return dict(status='undecided', reason='Assembly does not cover all target vertices')
            if any(not all(a.equal(x,y) for x,y in zip(points[v], root_fixed[v]))
                   for v in root_fixed):
                raise ArithmeticError('Assembly changed an anchored coordinate')
            return dict(status='finite', poses=[dict(points=points)])
        # The same exact cyclic-interface inference serves every pair, even
        # inside a larger component graph. Its center/axis relations can prove
        # a cycle inconsistent before constructing any enlarged coordinates.
        interfaces = {}
        for fixed,moving in combinations(ids,2):
            interface = recognize(faces,current[fixed],current[moving],a)
            if interface is not None:
                interfaces[(fixed,moving)] = interface
        obstruction = triangle_obstruction(interfaces,a)
        if obstruction is not None:
            counters['structural_cycle_exclusions'] += 1
            emit('assembly interface cycle excluded',**obstruction)
            return dict(status='empty',poses=[],proof=obstruction)
        choices = []
        # Strategy limits do not remove any realization. If none of these
        # joins succeeds, the full residual constraint system is still tried;
        # inability to solve it remains an explicit unresolved result.
        per_size = max(1, (max_join_attempts-1)//max(1,min(max_cluster,len(ids))-1))
        for size in range(2, min(max_cluster, len(ids))+1):
            groups = [c for c in combinations(ids, size) if _connected(c, constraints)]
            groups.sort(key=lambda group: (-sum(c['a'][0] in group and c['b'][0] in group
                                                for c in constraints), group))
            choices.extend(groups[:per_size])
        choices = choices[:max_join_attempts-1]
        if tuple(ids) not in choices:
            choices.append(tuple(ids))
        for chosen in choices:
            local = [c for c in constraints if c['a'][0] in chosen and c['b'][0] in chosen]
            fixed = anchor if anchor in chosen else min(chosen)
            key = None
            if attempt_ledger is not None:
                try:
                    key = join_key(faces, {cid:current[cid] for cid in chosen},
                                   local, fixed, max_variables)
                except (Undecided, TypeError, ValueError):
                    # Reuse is an optimization, never a new prerequisite for
                    # running the ordinary exact pose solver.
                    pass
            join_allowance = allowance(len(chosen)==len(ids))
            prior = recalled(attempt_ledger, key, join_allowance)
            if prior is not None:
                counters['joins_reused'] += 1
                trial = dict(components=list(chosen), status=prior['status'],
                             proof=prior.get('proof'), reason=prior.get('reason'),
                             reused=True)
                trials.append(trial)
                emit('assembly join reused', **trial)
                # Reusing failure changes scheduling only. All equations,
                # components and unresolved relations remain in this visit.
                continue
            emit('assembly join start', components=list(chosen), components_remaining=len(ids),
                 constraints=len(local), kind='pair' if len(chosen)==2 else 'collective loop closure')
            if len(chosen) == 2:
                moving = next(cid for cid in chosen if cid != fixed)
                distances, coincidences = [], []
                for c in local:
                    left, right = c['a'], c['b']
                    if left[0] != fixed:
                        left, right = right, left
                    if c['kind'] == 'distance':
                        distances.append((left[1], right[1], c['squared']))
                    else:
                        coincidences.append((left[1], right[1]))
                interface = interfaces.get((fixed,moving))
                # When a non-minimal anchor reverses a recognized pair, infer
                # its reversed chart rather than silently reversing the map.
                if interface is None and tuple(sorted(chosen)) in interfaces:
                    interface = recognize(faces,current[fixed],current[moving],a)
                result = try_pair(faces,current[fixed],current[moving],distances,
                                  coincidences,a,emit,interface=interface)
                if result is None:
                    result = try_trapezoid(current[fixed], current[moving], distances,
                                           coincidences, arithmetic=a, progress=emit)
                if result is not None:
                    counters['structural_pair_joins'] += 1
                else:
                    join_allowance = allowance(len(chosen)==len(ids))
                    result = solve_pair(current[fixed], current[moving], distances,
                                        coincidences=coincidences, max_seconds=join_allowance,
                                        max_variables=max_variables, progress=emit)
                if result['status'] == 'finite':
                    for pose in result['poses']:
                        pose['component_points'] = {fixed: pose['component_points'][0],
                                                    moving: pose['component_points'][1]}
            else:
                join_allowance = allowance(len(chosen)==len(ids))
                result = solve_cluster({cid: current[cid] for cid in chosen}, local,
                                       anchor=fixed, max_seconds=join_allowance,
                                       max_variables=max_variables, progress=emit)
            if result['status'] in ('finite','empty'):
                require_complete(result,'Rigid-component pair/cluster enumeration')
            remember(attempt_ledger, key, join_allowance, result)
            counters['joins_tried'] += 1
            trial = dict(components=list(chosen), status=result['status'],
                         proof=result.get('proof'), reason=result.get('reason'))
            trials.append(trial)
            emit('assembly join finished', **trial)
            if result['status'] == 'empty':
                return dict(status='empty', poses=[], proof=trial)
            if result['status'] != 'finite':
                # The original constraints remain in current. In particular a
                # flexible pair is never discretized, excluded, or fixed.
                continue
            counters['finite_cluster_contractions'] += 1
            answers = []
            for pose in result['poses']:
                merged = _merge(current, chosen, pose, a, anchor)
                if len(merged) == 1:
                    grown = [merged]
                else:
                    keep = anchor if anchor in chosen else min(chosen)
                    q = merged[keep]
                    _, contradiction = constraints_for(faces, {keep:q}, a)
                    if contradiction:
                        continue
                    contained = [i for i,f in enumerate(faces) if set(f) <= set(q)]
                    emit('assembly merged-piece growth', component=keep,
                         faces=len(contained), vertices=len(q))
                    saturated = grow_piece(faces, contained, q, a, emit,
                        pose_id='merged-'+str(keep), max_poses=None,
                        deadline=None if max_seconds is None else began+max_seconds,
                        regional_growth=regional_growth)
                    if not saturated.get('exhaustive'):
                        return dict(status='undecided', reason=saturated.get('reason'),
                                    saturation=saturated)
                    require_complete(saturated,'Merged component saturation',flag='exhaustive')
                    grown = [dict(merged) for _ in saturated['poses']]
                    for next_components, child in zip(grown, saturated['poses']):
                        next_components[keep] = child['points']
                for next_components in grown:
                    branch = visit(next_components, terminal_metrics_proved=len(next_components)==1)
                    if branch['status'] not in ('finite', 'empty'):
                        return branch
                    answers.extend(branch.get('poses', []))
            return dict(status='finite' if answers else 'empty', poses=answers)
        return dict(status='undecided', reason='No finite component contraction established; '
                    'flexible and unresolved relations remain in the assembly graph',
                    remaining_components=ids)

    result = visit(components)
    result.update(complete=result['status'] in ('finite','empty'),
                  assembly=dict(trials=trials, statistics=dict(counters),
                                regional_growth=regional_growth,
                                elapsed_seconds=time.monotonic()-began))
    return result


def extend(faces, current_face_indices, fixed_points, progress=None, options=None,
           arithmetic=None, *, regional_growth=True, attempt_ledger=None):
    """Cover C separately for each saturated intrinsic placement, then join.

    Choosing a piece is a strategy; choosing one of its complete intrinsic
    poses is a branch. In particular different poses may grow to different
    face/vertex sets. A proved empty independent bank excludes C itself.
    ``regional_growth`` is one fixed strategy for the whole coverage search,
    including discovery, connector pieces, and postmerge saturation.
    """
    from .components import discover, grow_piece
    from .polynomial import gauge_polygon
    a = arithmetic or ExactArithmetic()
    options = dict(options or {})
    target_vertices = {v for face in faces for v in face}
    current_vertices = {v for fi in current_face_indices for v in faces[fi]}
    if set(fixed_points) != current_vertices:
        raise ValueError('Component assembly must fix exactly the current fragment')
    began = time.monotonic()
    deadline = None if options.get('max_seconds') is None else began+options['max_seconds']
    discoveries, outcomes, plans = [], [], []
    discovery_cache = {}

    def emit(event, payload=None, **kw):
        if progress:
            progress(event, dict(payload or {}, **kw))

    def remaining():
        return None if deadline is None else max(0.0,deadline-time.monotonic())

    def unresolved(reason, **extra):
        return dict(status='undecided', complete=False, poses=[], reason=reason, **extra)

    def class_death(bank):
        return dict(status='empty', complete=True, class_excluded=True, poses=[],
                    proof=dict(reason='A prescribed independent piece has no admissible realization',
                               seed_faces=bank.get('seed_faces',bank.get('face_indices')),
                               exhaustive_bank=bank))

    def cover(current, selected):
        if deadline is not None and time.monotonic() >= deadline:
            return unresolved('Component assembly time allowance exhausted')
        blocked = {v:p for points in current.values() for v,p in points.items()}
        if set(blocked) == target_vertices:
            exact = dict(faces=faces, anchor=0, components=[
                dict(id=cid,face_indices=selected[cid],points=encode_points(points))
                for cid,points in current.items()])
            plans.append(exact)
            emit('assembly plan ready', components=len(current), plan=len(plans), exact_input=exact)
            result = assemble(faces, current, arithmetic=a, progress=emit,
                max_seconds=remaining(), max_variables=options.get('max_variables',8),
                max_cluster=options.get('max_cluster',4),
                max_join_attempts=options.get('max_join_attempts',16),
                regional_growth=regional_growth, attempt_ledger=attempt_ledger)
            if result['status'] in ('finite','empty'):
                require_complete(result,'Whole component assembly')
            outcomes.append({k:v for k,v in result.items() if k != 'poses'})
            return result
        # Only the blocked labels affect seed selection. Values in different
        # component frames must never be combined as absolute coordinates.
        cache_key = (regional_growth,tuple(sorted(blocked)))
        if cache_key not in discovery_cache:
            found = discover(faces, sorted({i for ids in selected.values() for i in ids}),
                             blocked, a, progress=emit,
                             options=dict(max_seeds=options.get('max_seeds',4),
                                          max_poses=None, max_seconds=remaining()),
                             regional_growth=regional_growth)
            discovery_cache[cache_key] = found
            discoveries.append({k:v for k,v in found.items() if k != 'components'})
        found = discovery_cache[cache_key]
        if found['status'] == 'undecided':
            return unresolved(found.get('reason','Independent component search unresolved'))
        candidates = found.get('components', [])
        if candidates:
            bank = max(candidates, key=lambda c:(len(c.get('vertex_labels',[])),
                                                len(c['face_indices'])))
            require_complete(bank,'Discovered component bank',flag='exhaustive')
            if not bank['poses']:
                return class_death(bank)
        else:
            # No disjoint seed remains. A regular connector face can still be
            # realized independently; common labels are later joined by exact
            # coincidences. Saturate this piece too, before any assembly.
            _, fi = max((len(set(f)-set(blocked)),i) for i,f in enumerate(faces)
                        if set(f)-set(blocked))
            bank = grow_piece(faces,[fi],gauge_polygon(faces[fi]),a,emit,
                              pose_id='connector-'+str(fi),max_poses=None,deadline=deadline,
                              regional_growth=regional_growth)
            if not bank.get('exhaustive'):
                return unresolved(bank.get('reason','Connector piece unresolved'))
            if not bank['poses']:
                return class_death(bank)
        require_complete(bank,'Component coverage bank',flag='exhaustive')
        cid = max(current)+1
        answers = []
        for index,pose in enumerate(bank['poses'],1):
            if not set(pose['points'])-set(blocked):
                raise ArithmeticError('A discovered piece did not cover a new target vertex')
            next_components = dict(current)
            next_components[cid] = pose['points']
            next_selected = dict(selected)
            next_selected[cid] = pose['face_indices']
            emit('assembly component ready', component=cid, intrinsic_pose=index,
                 intrinsic_poses=len(bank['poses']), faces=len(pose['face_indices']),
                 vertices=len(pose['points']), vertices_covered=len(set(blocked)|set(pose['points'])))
            result = cover(next_components,next_selected)
            if result.get('class_excluded'):
                return result
            if result['status'] not in ('finite','empty'):
                return result
            answers.extend(result.get('poses',[]))
        return dict(status='finite' if answers else 'empty', complete=True, poses=answers)

    result = cover({0:fixed_points},{0:list(current_face_indices)})
    result['face_indices'] = list(range(len(faces))) if result['status']=='finite' else list(current_face_indices)
    result['minimum_proved'] = False
    for index,pose in enumerate(result.get('poses',[]),1):
        pose['id'] = 'assembly-'+str(index)
    result.setdefault('proof',dict(method='Exhaustive independently saturated piece banks and exact relative-pose assembly',
                                   completed_assembly_plans=len(plans)))
    result['assembly'] = dict(plans=plans,outcomes=outcomes,discovery=discoveries,
                              regional_growth=regional_growth,
                              elapsed_seconds=time.monotonic()-began)
    return result
