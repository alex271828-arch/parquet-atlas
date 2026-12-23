"""Structural proposals for small anchored distance circuits.

This module plans constructions; it never decides rigidity, feasibility, or
exhaustiveness of a solution bank. A solver must impose every returned metric
constraint and every indicated exceptional-rank branch. No coordinate or
candidate identifier is used to choose a mathematical family.
"""
from itertools import combinations
from .polygon import chord_squared


def face_chord_constraints(faces, vertices=None):
    """All prescribed chords, retaining even conflicting prescriptions.

    A partially selected polygon still contributes any chord whose endpoints
    are selected. Such a chord must not disappear merely because the whole
    face cannot yet be constructed.
    """
    selected = None if vertices is None else set(vertices)
    records = {}
    for fi, face in enumerate(faces):
        if len(face) < 3 or len(set(face)) != len(face):
            raise ValueError('Expected ordinary target face cycles')
        for i, j in combinations(range(len(face)), 2):
            u, v = sorted((face[i], face[j]))
            if selected is not None and not {u, v} <= selected:
                continue
            squared = chord_squared(len(face), j-i)
            key = (u, v, squared)
            record = records.setdefault(key, dict(vertices=[u, v], squared=squared,
                                                  supporting_faces=[]))
            record['supporting_faces'].append(fi)
    return list(records.values())


def _key(constraint):
    return (*constraint['vertices'], constraint['squared'])


def _incident(constraints, vertex, known):
    return [c for c in constraints if vertex in c['vertices'] and
            next(v for v in c['vertices'] if v != vertex) in known]


def _centers(constraints, vertex):
    # Different prescriptions for the same pair are kept as closure equations;
    # they do not count as additional sphere centers.
    result = {}
    for c in constraints:
        center = next(v for v in c['vertices'] if v != vertex)
        result.setdefault(center, c)
    return result


def _sphere_basis(centers, faces):
    triples = list(combinations(sorted(centers), 3))
    for triple in triples:
        radii = [centers[v]['squared'] for v in triple]
        if all(r == radii[0] for r in radii):
            return triple, 'equal_radii', False
    for triple in triples:
        if any(set(triple) <= set(face) for face in faces):
            return triple, 'regular_face_centers', False
    return triples[0], 'generic_affine_rank', True


def _plan(faces, constraints, fixed, seed, max_steps):
    target = {v for face in faces for v in face}
    known = set(fixed)
    consumed = {_key(c) for c in constraints if set(c['vertices']) <= known}
    steps = []
    seed_step = None
    if seed is not None:
        incident = _incident(constraints, seed, known)
        centers = _centers(incident, seed)
        # Equal radii first is an economy choice, never a completeness rule.
        pair = min(combinations(sorted(centers), 2),
                   key=lambda p: (centers[p[0]]['squared'] != centers[p[1]]['squared'], p))
        basis = [centers[v] for v in pair]
        seed_step = dict(kind='two_sphere_parameter', vertex=seed, centers=list(pair),
                         constraints=basis,
                         obligations=['Centers are distinct exact fixed points.',
                             'Classify the exact two-sphere intersection: empty, tangent point, or circle.',
                             'A circle chart must include its projective point at infinity.'])
        consumed.update(map(_key, basis));known.add(seed)
    closure = []
    first_closure = None
    while max_steps is None or len(steps) < max_steps:
        # Detect constraints made available by the last construction before
        # doing any further work. They may be redundant; only the exact solver
        # may decide that, and their presence alone does not prove rigidity.
        fresh = [c for c in constraints if set(c['vertices']) <= known and _key(c) not in consumed]
        if fresh:
            closure = fresh
            first_closure = len(steps)
            break
        affine = []
        for fi, face in enumerate(faces):
            present = [v for v in face if v in known]
            missing = [v for v in face if v not in known]
            if len(face) > 3 and len(present) >= 3 and missing:
                affine.append((len(missing), fi, present[:3], missing))
        if affine:
            _, fi, references, added = min(affine)
            face = faces[fi]
            implied = [c for c in constraints if fi in c['supporting_faces']]
            steps.append(dict(kind='regular_face_affine_completion', face_index=fi,
                              reference_vertices=references, new_vertices=added,
                              obligations=['Impose every exact chord among the three reference vertices.',
                                  'Use the ordinary regular polygon affine map in the prescribed cyclic order.',
                                  'Three distinct vertices of that regular polygon are noncollinear.']))
            known.update(added);consumed.update(map(_key, implied))
            continue
        choices = []
        for vertex in sorted(target-known):
            incident = _incident(constraints, vertex, known)
            centers = _centers(incident, vertex)
            if len(centers) >= 3:
                choices.append((-len(incident), vertex, incident, centers))
        if not choices:
            break
        _, vertex, incident, centers = min(choices, key=lambda x: x[:2])
        triple, justification, rank_branch = _sphere_basis(centers, faces)
        basis = [centers[v] for v in triple]
        steps.append(dict(kind='three_sphere_intersection', vertex=vertex,
                          centers=list(triple), constraints=basis,
                          other_known_centers=sorted(set(centers)-set(triple)),
                          finite_chart_reason=justification,
                          exceptional_rank_branch_required=rank_branch,
                          obligations=[
                              'Retain both real intersections and an exact tangent once; reject only proved emptiness.',
                              'Maintain distinctness of every placed target vertex.',
                              ('Three distinct equal-radius centers: noncollinear gives at most two points; '
                               'collinear gives no common point.' if justification == 'equal_radii' else
                               'Impose all reference-center regular-face chords to establish noncollinearity.'
                               if justification == 'regular_face_centers' else
                               'If the centers are collinear, solve the resulting lower-rank sphere relation '
                               'separately; do not discard its possible circle family.')]))
        consumed.update(map(_key, basis));known.add(vertex)
    selected_constraints = [c for c in constraints if set(c['vertices']) <= known]
    selected_faces = [i for i, face in enumerate(faces) if set(face) <= known]
    supporting_faces = sorted({i for c in selected_constraints for i in c['supporting_faces']})
    return dict(kind='anchored_metric_circuit_proposal', seed=seed_step, steps=steps,
                placed_vertices=sorted(known), new_vertices=sorted(known-set(fixed)),
                completed_face_indices=selected_faces, supporting_face_indices=supporting_faces,
                constraints=selected_constraints, closure_constraints=closure,
                first_closure_after_steps=first_closure,
                pending_vertices=sorted(target-known),
                nominal_continuous_parameters=0 if seed is None else 1,
                parameter_bound_unconditional=not any(s.get('exceptional_rank_branch_required',False) for s in steps),
                solver_obligations=[
                    'No rigidity, nonemptiness, finite root count, or complete bank is asserted by this proposal.',
                    'Solve the selected exact equations, all chart exceptions and distinctness constraints.',
                    'Every chord is retained, including chords of incompletely constructed faces.',
                    'Do not fix the initial circle parameter to a sampled value.',
                    'Geometry must be verified before accepting a realized extension.'])


def plan_circuits(faces, fixed_vertices, *, max_plans=24, max_steps=64):
    """Propose earliest closure prefixes of seeded exact point constructions.

    All proposals refer to the same fixed anchor and original target equations.
    Choosing a proposal is a strategy, not a branch of the realization space.
    A failed or positive-dimensional proposal must preserve the original parent.
    """
    faces = [list(face) for face in faces]
    fixed = set(fixed_vertices)
    target = {v for face in faces for v in face}
    if not fixed <= target:
        raise ValueError('Fixed vertices are absent from the target')
    if max_plans is not None and max_plans < 0:
        raise ValueError('Negative proposal allowance')
    if max_steps is not None and max_steps < 0:
        raise ValueError('Negative construction allowance')
    constraints = face_chord_constraints(faces)
    # An already finitely constructible point/face needs no parameter at all.
    direct = _plan(faces, constraints, fixed, None, max_steps)
    proposals = [direct] if direct['new_vertices'] else []
    for vertex in sorted(target-fixed):
        if len(_centers(_incident(constraints, vertex, fixed), vertex)) < 2:
            continue
        proposal = _plan(faces, constraints, fixed, vertex, max_steps)
        if proposal['closure_constraints']:
            proposals.append(proposal)
    proposals.sort(key=lambda p: (p['nominal_continuous_parameters'],len(p['new_vertices']),
                                 len(p['constraints']),p['new_vertices']))
    seen = set(); result = []
    for p in proposals:
        signature = tuple(p['placed_vertices'])
        if signature in seen:
            continue
        seen.add(signature);result.append(p)
        if max_plans is not None and len(result) >= max_plans:
            break
    return result if max_plans != 0 else []
