"""Exact plans for one-circle constructions with dependent sphere lifts.

This compiler does not solve a closure equation or certify rigidity.  Its
finite, deterministic search chooses coordinate representations, not branches
of the realization space.  A chosen representation covers every proper metric
placement only when its recorded denominator obligations are discharged.  In
particular a zero Gram determinant is never silently discarded.

All original face chords remain in ``constraints``.  A chord is removed from
the closing list only by an explicit construction identity.  Numerical rank,
coordinate sampling, and graph counts play no part in those identities.
"""
from itertools import combinations

import sympy as S

from srp_realizer._island_support.srp_exact.arithmetic import arithmetic_for, Undecided
from srp_realizer._island_support.srp_exact.circle_circuit import _reference_affine_coefficients
from srp_realizer._island_support.srp_exact.metric_propagation import face_chord_constraints


def _pair(u, v):
    return tuple(sorted((u, v)))


def _dot_distance(a, p, q):
    d = a.sub(p, q)
    return a.simplify(a.dot(d, d))


def _gram_proof(centers, radii, established, a):
    """Sufficient noncollinearity proofs on the proper metric solution set.

    The last two proofs use distinct target labels.  They assert no lower
    numerical bound: the evaluator must still enclose/divide the actual Gram
    determinant, refining where needed.
    """
    A, B, C = centers
    lengths = {name: established.get(_pair(u, v))
               for name, (u, v) in dict(uu=(A, B), vv=(A, C), bc=(B, C)).items()}
    if all(x is not None for x in lengths.values()):
        uu, vv, bc = (lengths[k] for k in ('uu', 'vv', 'bc'))
        uv = a.divide(uu + vv - bc, 2)
        determinant = a.simplify(uu*vv - uv*uv)
        sign = a.sign(determinant)
        if sign > 0:
            return dict(status='proved_nonzero', method='established_center_triangle',
                        gram_squared=determinant), lengths
        if sign < 0:
            return dict(status='inconsistent_metric', method='negative_center_gram',
                        gram_squared=determinant), lengths
    if all(a.equal(radii[0], r) for r in radii[1:]):
        return dict(status='proved_on_proper_solutions',
                    method='three_distinct_equal_radius_centers',
                    proof='A line meets a sphere in at most two points; three distinct collinear centers cannot all have the same distance to the new vertex.',
                    requires_distinct_labels=list(centers)), lengths
    # Equal spokes imply C=B or C=2A-B if the centers are collinear.
    # C=B is forbidden by proper embedding.  The antipodal case requires
    # (|AB|²+rA-rB)/2+(|AC|²+rA-rC)/2=0.
    uu, vv = lengths['uu'], lengths['vv']
    if uu is not None and vv is not None and a.equal(uu, vv) and a.sign(uu) > 0:
        obstruction = a.simplify(uu + radii[0] - a.divide(radii[1]+radii[2], 2))
        if not a.equal(obstruction, 0):
            return dict(status='proved_on_proper_solutions',
                        method='equal_spokes_antipodal_contradiction',
                        spoke_squared=uu, antipodal_obstruction=obstruction,
                        requires_distinct_labels=[B, C]), lengths
    return dict(status='exceptional_stratum_required', method='unproved_center_rank',
                zero_case='Solve the collinear/coincident-center sphere system separately or report unresolved; never discard it.'), lengths


def _circle(seed, pair, fixed, metric, a):
    A, B = pair
    axis = a.sub(fixed[B], fixed[A])
    d = a.simplify(a.dot(axis, axis))
    if a.sign(d) <= 0:
        return dict(status='unsupported', reason='Initial circle centers are not distinct',
                    vertex=seed, centers=list(pair))
    rA, rB = (metric[_pair(seed, v)] for v in pair)
    h = a.divide(rA-rB+d, 2*d)
    center = tuple(a.linear_combination((1, fixed[A][j]), (h, axis[j])) for j in range(3))
    radius = a.simplify(rA-h*h*d)
    sign = a.sign(radius)
    if sign < 0:
        return dict(status='empty', reason='Disjoint initial two-sphere locus',
                    vertex=seed, centers=list(pair), radius_squared=radius)
    if sign == 0:
        return dict(status='point', vertex=seed, centers=list(pair), center=center,
                    radius_squared=radius, radii_squared=[rA, rB],
                    basis_u=(S.S.Zero,)*3, basis_v=(S.S.Zero,)*3, charts=[],
                    coverage='The two-sphere locus is exactly the single center point.')
    for coordinate_axis in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        u = a.cross(axis, coordinate_axis)
        uu = a.simplify(a.dot(u, u))
        if a.sign(uu) > 0:
            break
    v = a.cross(axis, u)
    su = a.sqrt(a.divide(radius, uu))
    sv = a.sqrt(a.divide(radius, d*uu))
    u = tuple(a.multiply(su, x) for x in u)
    v = tuple(a.multiply(sv, x) for x in v)
    # Each rational chart covers a closed semicircle.  Their endpoints
    # overlap; neither chart has a pole in its compact parameter interval.
    return dict(status='circle', vertex=seed, centers=list(pair), center=center,
                axis=tuple(axis), axis_squared=d, radius_squared=radius,
                radii_squared=[rA, rB], basis_u=u, basis_v=v,
                charts=[dict(id='positive_u', parameter_interval=[-1, 1], u_sign=1, v_sign=1),
                        dict(id='negative_u', parameter_interval=[-1, 1], u_sign=-1, v_sign=1)],
                formula='center + u_sign*basis_u*(1-t*t)/(1+t*t) + v_sign*basis_v*2*t/(1+t*t)',
                coverage='Both closed semicircles cover the entire circle, including both rational-chart poles; shared endpoints may be deduplicated only after certification.')


def _ordered_centers(triple, metric):
    # Equal known spokes frequently give a simple Gram-rank certificate.
    for first in sorted(triple):
        others = sorted(set(triple)-{first})
        left, right = metric.get(_pair(first, others[0])), metric.get(_pair(first, others[1]))
        if left is not None and left == right:
            return (first, *others)
    return tuple(sorted(triple))


def _schedule(faces, face_ids, fixed, target, metric, seed, pair, max_steps):
    """Cheap proposal search; geometry is certified in the selected plan."""
    known = set(fixed) | {seed}
    depth = {v: 0 for v in known}
    adjacency = {v: set() for v in target | set(fixed)}
    for u, v in metric:
        adjacency[u].add(v)
        adjacency[v].add(u)
    steps, lifts = [], 0
    while target-known and len(steps) < max_steps:
        affine = []
        for fi in face_ids:
            face = faces[fi]
            present = sorted(set(face) & known, key=lambda v: (depth[v], v))
            missing = sorted(set(face)-known)
            if len(present) >= 3 and missing:
                refs = present[:3]
                affine.append((-len(missing), max(depth[v] for v in refs), fi, refs, missing))
        if affine:
            _, _, fi, refs, missing = min(affine)
            steps.append(dict(kind='affine', face_index=fi, references=refs, vertices=missing))
            for vertex in missing:
                known.add(vertex)
                depth[vertex] = max(depth[v] for v in refs)
            continue
        choices = []
        for vertex in sorted(target-known):
            for triple in combinations(sorted(adjacency[vertex] & known), 3):
                centers = _ordered_centers(triple, metric)
                choices.append((max(depth[v] for v in centers), sum(depth[v] for v in centers), vertex, centers))
        if not choices:
            break
        _, _, vertex, centers = min(choices)
        lifts += 1
        steps.append(dict(kind='sphere', vertex=vertex, centers=list(centers)))
        known.add(vertex)
        depth[vertex] = max(depth[v] for v in centers)+1
    return dict(seed=seed, centers=list(pair), steps=steps, lifts=lifts,
                pending_vertices=sorted(target-known), dependency_depth=max(depth.values(), default=0))


def _materialize(proposal, faces, face_ids, fixed, constraints, metric, a):
    circle = _circle(proposal['seed'], proposal['centers'], fixed, metric, a)
    if circle['status'] in ('empty', 'unsupported'):
        return circle
    established = {_pair(u, v): _dot_distance(a, fixed[u], fixed[v])
                   for u, v in combinations(sorted(fixed), 2)}
    ledger = [dict(kind='fixed_anchor', pairs=[list(p) for p in sorted(established)])]
    seed = proposal['seed']
    for center, radius in zip(circle['centers'], circle['radii_squared']):
        established[_pair(seed, center)] = radius
    ledger.append(dict(kind='two_sphere_locus', vertex=seed,
                       pairs=[list(_pair(seed, v)) for v in circle['centers']]))
    steps, guards = [], []
    for source in proposal['steps']:
        step = dict(source)
        if step['kind'] == 'sphere':
            vertex, centers = step['vertex'], step['centers']
            radii = [metric[_pair(vertex, v)] for v in centers]
            guard, lengths = _gram_proof(centers, radii, established, a)
            step.update(radii_squared=radii, gram_guard=guard,
                        established_center_metric={k: x for k, x in lengths.items() if x is not None},
                        branches=[-1, 1], tangent_policy='Keep the zero-height placement once; both signs are permitted and may coincide.')
            guards.append(dict(step=len(steps), vertex=vertex, **guard))
            added = [_pair(vertex, v) for v in centers]
            established.update(zip(added, radii))
            ledger.append(dict(kind='three_sphere_construction', step=len(steps),
                               pairs=[list(p) for p in added], conditional_on='Nonzero Gram determinant and nonnegative height squared.'))
        else:
            fi, references = step['face_index'], step['references']
            face = faces[fi]
            weights = _reference_affine_coefficients(len(face), tuple(face.index(v) for v in references))
            step['weights'] = {v: list(weights[face.index(v)]) for v in step['vertices']}
            step['face_vertices'] = list(face)
            refs_established = all(_pair(u, v) in established and
                                   a.equal(established[_pair(u, v)], metric[_pair(u, v)])
                                   for u, v in combinations(references, 2))
            step['reference_triangle_metric_established'] = refs_established
            step['division_guard'] = 'Only nonzero constants of the regular reference polygon; no unknown-coordinate determinant is inverted.'
            if refs_established:
                # Already present nonreference corners were not assigned by
                # this affine map.  Their position is still constrained by
                # the original chords, even when four or more face labels
                # were available.  Never infer their metric from the three
                # reference points alone.
                guaranteed = sorted(set(references) | set(step['vertices']))
                added = [_pair(u, v) for u, v in combinations(guaranteed, 2)]
                established.update({p: metric[p] for p in added})
                ledger.append(dict(kind='affine_regular_polygon', face_index=fi, step=len(steps),
                                   pairs=[list(p) for p in sorted(added)], references=references,
                                   guaranteed_vertices=guaranteed,
                                   proof='Established congruent noncollinear reference triangle and exact ordinary polygon affine weights.'))
        steps.append(step)
    established_ids, closing = [], []
    for row in constraints:
        pair = tuple(row['vertices'])
        if pair in established and a.equal(established[pair], row['squared']):
            established_ids.append(row['id'])
        else:
            closing.append(row['id'])
    return dict(status='compiled', circle=circle, steps=steps,
                face_indices=list(face_ids), faces=[list(faces[i]) for i in face_ids],
                fixed_points=dict(fixed), target_vertices=sorted({v for i in face_ids for v in faces[i]}),
                constraints=constraints, established_constraint_ids=established_ids,
                established_metric=[dict(vertices=list(p), squared=d) for p, d in sorted(established.items())],
                metric_ledger=ledger, closing_constraint_ids=closing,
                gram_guards=guards, pending_vertices=proposal['pending_vertices'],
                lifts=proposal['lifts'], dependency_depth=proposal['dependency_depth'],
                nominal_continuous_parameters=1 if circle['status']=='circle' else 0,
                covers_proper_metric_placements=not proposal['pending_vertices'] and
                    all(g['status'] in ('proved_nonzero', 'proved_on_proper_solutions') for g in guards),
                roots_enumerated=False, geometry_certified=False)


def compile_construction(faces, fixed, *, face_indices=None, max_plans=128, max_steps=128, progress=None):
    """Compile a bounded, exact construction plan for an anchored region.

    ``faces`` retains original global face indices; ``face_indices`` selects
    the region to solve.  Every selected face contributes *all* its chords.
    Fixed points outside that region are allowed as additional known labels,
    but introduce no unrequested distance constraints.  SymPy constants in
    the returned dictionaries are serialized by ``srp_islands.runtime.wire``.

    ``compiled`` is a coordinate representation, never a solution certificate.
    A false ``covers_proper_metric_placements`` requires the consumer to solve
    the named exceptional strata or return unresolved.  Limits only truncate
    representation search; they never prune metric solutions.
    """
    if max_plans <= 0 or max_steps < 0:
        raise ValueError('Construction search requires positive plan allowance and nonnegative step allowance')
    faces = [list(face) for face in faces]
    face_ids = sorted(set(range(len(faces)) if face_indices is None else face_indices))
    if any(i < 0 or i >= len(faces) for i in face_ids):
        raise ValueError('Face index outside target')
    try:
        fixed = {int(v): tuple(S.sympify(x) for x in xyz) for v, xyz in fixed.items()}
    except (TypeError, S.SympifyError) as error:
        return dict(status='unsupported', complete=False,
                    reason='This compiler requires exact constant anchor coordinates: '+str(error))
    if any(len(xyz) != 3 for xyz in fixed.values()):
        raise ValueError('Expected three coordinates per fixed vertex')
    if any(x.free_symbols or x.has(S.Float, S.nan, S.zoo, S.oo, -S.oo)
           for xyz in fixed.values() for x in xyz):
        raise ValueError('Expected exact finite constant anchor coordinates')
    a = arithmetic_for(fixed)
    target = {v for i in face_ids for v in faces[i]}
    if not target:
        return dict(status='unsupported', complete=False, reason='No selected target faces')
    raw = face_chord_constraints([faces[i] for i in face_ids])
    constraints, metric = [], {}
    try:
        for row in raw:
            row = dict(row)
            row['supporting_faces'] = [face_ids[i] for i in row['supporting_faces']]
            row['id'] = len(constraints)
            pair = tuple(row['vertices'])
            if pair in metric and not a.equal(metric[pair], row['squared']):
                return dict(status='empty', complete=True, reason='Conflicting prescribed chords', conflict=row)
            metric.setdefault(pair, row['squared'])
            constraints.append(row)
            if set(pair) <= set(fixed) and not a.equal(_dot_distance(a, fixed[pair[0]], fixed[pair[1]]), row['squared']):
                return dict(status='empty', complete=True, reason='Fixed anchor violates a prescribed chord', conflict=row)
        for u, v in combinations(sorted(fixed), 2):
            if a.equal(_dot_distance(a, fixed[u], fixed[v]), 0):
                return dict(status='empty', complete=True, proper_only=True,
                            reason='Distinct fixed target labels coincide', labels=[u, v])
        adjacency = {v: set() for v in target}
        for u, v in metric:
            adjacency[u].add(v)
            adjacency[v].add(u)
        proposals, total_pairs = [], 0
        for seed in sorted(target-set(fixed)):
            pairs = list(combinations(sorted(adjacency[seed] & set(fixed)), 2))
            total_pairs += len(pairs)
            for pair in pairs:
                if len(proposals) < max_plans:
                    proposals.append(_schedule(faces, face_ids, fixed, target, metric, seed, pair, max_steps))
        proposals.sort(key=lambda p: (len(p['pending_vertices']), p['lifts'], p['dependency_depth'], p['seed'], p['centers']))
        audit = dict(candidate_pairs=total_pairs, examined_plans=len(proposals),
                     plan_limit=max_plans, step_limit=max_steps, search_truncated=total_pairs>max_plans)
        if not proposals:
            return dict(status='unsupported', complete=False, reason='No unknown vertex has two prescribed distances to fixed centers', search=audit)
        errors = []
        for proposal in proposals:
            if proposal['pending_vertices']:
                continue
            plan = _materialize(proposal, faces, face_ids, fixed, constraints, metric, a)
            if plan['status'] == 'empty':
                return dict(plan, complete=True, search=audit)
            if plan['status'] == 'unsupported':
                errors.append(plan)
                continue
            if progress:
                progress('dependent construction compiled', dict(lifts=plan['lifts'],
                    closure_constraints=len(plan['closing_constraint_ids']),
                    nominal_parameters=plan['nominal_continuous_parameters'],
                    exceptional_gram_strata=sum(g['status']=='exceptional_stratum_required' for g in plan['gram_guards'])))
            return dict(status='compiled', complete=False, selected_plan=plan, search=audit,
                        alternatives=[dict(seed=p['seed'], centers=p['centers'], lifts=p['lifts'],
                                           dependency_depth=p['dependency_depth'], pending_vertices=p['pending_vertices']) for p in proposals])
        return dict(status='unsupported', complete=False,
                    reason='No complete one-circle sphere/affine schedule in the bounded proposal collection',
                    search=audit, closest_plan=proposals[0], errors=errors)
    except Undecided as error:
        return dict(status='unsupported', complete=False,
                    reason='Exact construction coefficient decision is unavailable: '+str(error))
