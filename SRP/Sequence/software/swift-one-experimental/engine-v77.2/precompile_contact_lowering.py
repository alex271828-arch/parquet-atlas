"""Pure scheduling of checked necessary numerical constructions.

The caller supplies the source-bound contact detector/orientation functions and
an already checked original finite plan. No scalar arithmetic is performed.
Every original input equation remains an obligation of the consuming evaluator.
"""
from copy import deepcopy
from hashlib import sha256
from itertools import combinations
import json

SCHEMA = 'static-numerical-contact-lowering-v1'
_FIXED_GRAM_RULES = frozenset(('regular_face', 'positive_heron', 'five_distance_noncollinearity'))


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def lower(faces, plan, *, detect, orient, initial_known=None, check_deadline=None):
    """Return a fresh numerical list, preserving the original plan verbatim.

    detect(faces) and orient(faces, center, given_faces, known) are the checked
    proper-contact interfaces. Their source identities are bound by the caller.
    The supplied original sphere certificates are trusted planner metadata, not
    new proofs made by this cost-only helper. Unsupported input raises; it never
    returns an absence claim. Deadline failure returns no partial schedule.
    """
    def due():
        if check_deadline is not None:
            check_deadline()
    due()
    faces = deepcopy(faces)
    plan = deepcopy(plan)
    if not faces or any(not isinstance(f, list) or len(f) < 3 or
                        any(type(v) is not int for v in f) or len(set(f)) != len(f) for f in faces):
        raise ValueError('Original simple integer face cycles required')
    vertices = set().union(*map(set, faces))
    face_sets = list(map(set, faces))
    pairs = {tuple(sorted(pair)) for f in faces for pair in combinations(f, 2)}
    seed = plan['seed_vertices']
    if not seed or len(seed) != len(set(seed)) or not set(seed) <= vertices:
        raise ValueError('Invalid original seed labels')
    h = plan['hinge']
    edge = h['edge']
    if len(edge) != 2 or len(set(edge)) != 2 or not set(edge) <= set(seed):
        raise ValueError('The parameter axis must lie in the original seed')
    known = set(seed)
    if h['kind'] == 'circle':
        v = h['vertex']
        if v not in vertices or v in known:
            raise ValueError('Invalid original circle target')
        known.add(v)
    elif h['kind'] == 'hinge':
        fi = h['face']
        if type(fi) is not int or not 0 <= fi < len(faces) or not set(edge) <= face_sets[fi]:
            raise ValueError('Invalid original hinged face')
        known.update(face_sets[fi])
    else:
        raise ValueError('Only the existing one-circle parameter is supported')
    if initial_known is not None and set(initial_known) != known:
        raise ValueError('Actual seed/parameter labels differ from the original plan')
    initial = sorted(known)
    original = plan['steps']
    if not isinstance(original, list):
        raise ValueError('Expected original finite operation list')
    expected = set(known)
    targets = []
    for operation, step in enumerate(original):
        due()
        anchors = step['anchors']
        if len(anchors) != 3 or len(set(anchors)) != 3 or not set(anchors) <= expected:
            raise ValueError('Original finite operation is not dependency ordered')
        if step['kind'] == 'sphere':
            v = step['vertex']
            if v not in vertices or v in expected or any(tuple(sorted((v, a))) not in pairs for a in anchors):
                raise ValueError('Original sphere target/radii changed')
            if not isinstance(step.get('noncollinearity'), dict) or not step['noncollinearity'].get('rule'):
                raise ValueError('Original sphere needs its checked certificate')
            added = {v}
        elif step['kind'] == 'panel':
            fi = step['face']
            if type(fi) is not int or not 0 <= fi < len(faces) or not set(anchors) <= face_sets[fi]:
                raise ValueError('Original panel anchors changed')
            added = face_sets[fi] - expected
        else:
            raise ValueError('Only lowered original panel/sphere operations are supported')
        targets.append({step['vertex']} if step['kind'] == 'sphere' else face_sets[step['face']])
        expected.update(added)
    stars = detect(faces)
    if not isinstance(stars, list) or len({s['center'] for s in stars}) != len(stars):
        raise ValueError('Checked detector must return unique stars')
    steps, obligations, trials = [], [None] * len(original), []
    suppliers = {v: 'initial' for v in known}

    def contacts(labels):
        result = []
        for star in stars:
            due()
            fs = star['faces']
            if len(fs) != 4:
                raise ValueError('Checked detector star shape changed')
            for j in range(4):
                given = [fs[j], fs[(j + 1) % 4]]
                if not all(face_sets[f] <= labels for f in given):
                    continue
                witness = orient(faces, star['center'], given, labels)
                if witness is None:
                    continue
                rays = witness['rays']
                if (len(rays) != 4 or len(set(rays)) != 4 or
                        witness['center'] != star['center'] or not set(rays) <= vertices or
                        not {witness['center'], *rays[:3]} <= labels):
                    raise ValueError('Checked contact orientation changed')
                if rays[3] not in labels:
                    result.append(witness)
        return result

    def panel_closure(labels):
        """Incidence-only hypothetical support for a scheduling cost."""
        labels = set(labels)
        while True:
            due()
            gained = set().union(*(f - labels for f in face_sets if len(f & labels) >= 3))
            if not gained:
                return labels
            labels.update(gained)

    def fulfill():
        for i, target in enumerate(targets):
            if obligations[i] is None and target <= known:
                obligations[i] = dict(original_operation=i, original_sha256=digest(original[i]),
                    status='already_supplied', supplied_by=[[v, suppliers[v]] for v in sorted(target)])

    def emit(step, added, operation=None):
        due()
        if not added or added & known or not added <= vertices:
            raise AssertionError('Each numerical construction must add original labels')
        number = len(steps)
        step = deepcopy(step)
        step.update(numerical_id=number, original_operation=operation, added=sorted(added))
        steps.append(step)
        known.update(added)
        for v in added:
            suppliers[v] = number
        if operation is not None:
            obligations[operation] = dict(original_operation=operation,
                original_sha256=digest(original[operation]), status='emitted', numerical_id=number)
        fulfill()

    fulfill()
    while not expected <= known:
        due()
        ready_contacts = contacts(known)
        if ready_contacts:
            witness = min(ready_contacts, key=lambda w: (w['center'], tuple(w['given_faces']), tuple(w['rays'])))
            emit(dict(kind='contact', vertex=witness['rays'][3], center=witness['center'],
                      anchors=witness['rays'][:3], contact=witness), {witness['rays'][3]})
            continue
        ready_panels = [fi for fi, f in enumerate(face_sets) if len(f & known) >= 3 and f - known]
        if ready_panels:
            fi = min(ready_panels, key=lambda i: (-len(face_sets[i] - known), i))
            old = next((i for i, s in enumerate(original) if obligations[i] is None and
                        s['kind'] == 'panel' and s['face'] == fi and set(s['anchors']) <= known), None)
            step = original[old] if old is not None else dict(kind='panel', face=fi,
                anchors=[v for v in faces[fi] if v in known][:3], generated_from_original_face=True)
            emit(step, face_sets[fi] - known, old)
            continue
        choices = []
        for i, step in enumerate(original):
            due()
            if obligations[i] is not None or step['kind'] != 'sphere' or not set(step['anchors']) <= known:
                continue
            after = panel_closure(known | {step['vertex']})
            unlocked = len({w['rays'][3] for w in contacts(after)})
            fixed_pairs = sum(tuple(sorted(pair)) in pairs for pair in combinations(step['anchors'], 2))
            fixed_certificate = step['noncollinearity']['rule'] in _FIXED_GRAM_RULES
            score = [not fixed_certificate, -unlocked, -fixed_pairs, i]
            choices.append((score, i))
        if not choices:
            raise ValueError('No ready original sphere; original plan/lowering association changed')
        score, operation = min(choices)
        trials.append(dict(before_numerical_step=len(steps), known=sorted(known),
                           candidates=[dict(original_operation=i, score=s) for s, i in choices],
                           chosen_original_operation=operation))
        step = original[operation]
        emit(step, {step['vertex']}, operation)
    fulfill()
    if any(row is None for row in obligations):
        raise AssertionError('Original operation obligation was lost')
    due()
    return dict(schema=SCHEMA, faces_sha256=digest(faces), original_plan_sha256=digest(plan),
        initial_known=initial, original_target_labels=sorted(expected), reached_labels=sorted(known),
        numerical_steps=steps, original_obligations=obligations, sphere_cost_trials=trials,
        original_constraints=dict(faces_sha256=digest(faces), face_count=len(faces),
            metric_pair_count=len(pairs), metric_occurrence_count=sum(len(f) * (len(f) - 1) // 2 for f in faces),
            retained_by='All original input faces and every radius occurrence remain evaluator obligations'),
        original_plan_unchanged=True, all_original_obligations_accounted=True,
        cost_only=True, classification_complete=False, geometry_complete=False,
        counts=None, scope='Necessary proper-body cover; no scalar arithmetic, dimension, existence or timing claim')
