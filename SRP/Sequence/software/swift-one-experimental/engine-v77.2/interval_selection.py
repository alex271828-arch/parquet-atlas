"""Cost-only ordering from shared checked numerical lowering; no geometry."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import symbolic_plan as SL
import precompile_contact_lowering as CL
import precompile_contact as PC

SCHEMA = 'interval-plan-cost-order-v10'


def digest(value):
    return sha256(json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def face_digest(faces):
    return sha256(json.dumps(faces, separators=(',', ':'), allow_nan=False).encode()).hexdigest()


def _selected():
    for name, module in (('symbolic_plan.py', SL), ('structural.py', SL.structural),
                         ('precompile_contact_lowering.py', CL), ('precompile_contact.py', PC)):
        if Path(module.__file__).resolve() != Path(__file__).resolve().with_name(name):
            raise ValueError('Foreign saved-plan selector dependency: ' + name)


def _lower_for_cost(faces, candidate):
    if candidate.get('route') != 'external_prefix_closure_candidate': return SL.lower(faces, candidate)
    seed = candidate['seed']; best = candidate['best']; labels = seed['reached']; known = set(labels)
    vertices = set().union(*map(set, faces)); base = seed['base_face']
    if (not known or len(labels) != len(known) or not known <= vertices or seed['steps'] != []
            or type(seed['binary_steps']) is not int or seed['binary_steps'] != 0
            or seed['input_face_sha256'] != face_digest(faces) or type(base) is not int
            or not 0 <= base < len(faces) or not set(faces[base]) <= known):
        raise ValueError('Invalid supplied-prefix incidence metadata')
    data = SL.structural.prepare(faces); parameter = best['parameter']; edge = parameter['anchors']
    if len(edge) != 2 or len(set(edge)) != 2 or not set(edge) <= known:
        raise ValueError('Supplied-prefix parameter needs two distinct known labels')
    if parameter['kind'] == 'circle':
        v = parameter['vertex']; added = {v}
        if v in known or any(tuple(sorted((v,a))) not in data['metric'] for a in edge):
            raise ValueError('Supplied-prefix circle lacks original prescribed radii')
        hinge = dict(kind='circle', vertex=v, edge=list(edge))
    elif parameter['kind'] == 'hinged_face':
        fi = parameter['face']
        if type(fi) is not int or not 0 <= fi < len(faces): raise ValueError('Invalid supplied-prefix face')
        face = faces[fi]; a,b = edge; added = set(face) - known
        if set(face) & known != set(edge) or face[(face.index(a)+1)%len(face)] != b:
            raise ValueError('Supplied-prefix panel lacks its directed shared edge')
        hinge = dict(kind='hinge', face=fi, edge=list(edge))
    else: raise ValueError('Unsupported supplied-prefix parameter')
    if not added or added != set(parameter['added']): raise ValueError('Changed supplied-prefix parameter labels')
    steps,reached = SL.lower_steps(faces, best['tail']['steps'], known | added, data)
    if reached != set(best['tail']['reached']): raise ValueError('Changed supplied-prefix tail labels')
    return dict(base=base, seed_vertices=sorted(known), seed_steps=[], hinge=hinge, steps=steps,
                reached=sorted(reached), input_face_sha256=face_digest(faces), external_prefix_metadata_only=True)


def _metrics(faces, candidate, check_deadline):
    plan = _lower_for_cost(faces, candidate)
    vertices = set().union(*map(set, faces))
    full = set(plan['reached']) == vertices
    if type(candidate['best']['tail']['complete']) is not bool or candidate['best']['tail']['complete'] != full:
        raise ValueError('Saved full/partial plan association changed')
    seed = candidate['seed']; binary = seed['binary_steps']
    if type(binary) is not int or binary < 0 or binary != sum(s['kind'] in ('hinge', 'sphere') for s in seed['steps']):
        raise ValueError('Invalid saved finite seed binary cost')
    result = dict(full_tail=full, seed_finite_binary_steps=binary, seed_finite_steps=len(seed['steps']),
                  external_prefix_metadata_only=plan.get('external_prefix_metadata_only', False))
    if not full:
        return dict(result, partial_fallback=True, original_lowered_plan_sha256=digest(plan))
    lowered = CL.lower(faces, plan, detect=PC.detect, orient=PC.orient, check_deadline=check_deadline)
    pairs = {tuple(sorted(p)) for f in faces for p in combinations(f, 2)}
    known = set(plan['seed_vertices']); used = {p for p in pairs if set(p) <= known}
    h = plan['hinge']
    if h['kind'] == 'circle':
        known.add(h['vertex']); used.update(tuple(sorted((h['vertex'], a))) for a in h['edge'])
    else:
        known.update(faces[h['face']]); used.update(tuple(sorted(p)) for p in combinations(faces[h['face']], 2))
    depth = {v: 0 for v in known}; ancestors = {v: set() for v in known}
    weak = set(); spheres = contacts = 0; first = None

    def first_constraint(stage):
        available = sorted(p for p in pairs - used if set(p) <= known)
        if not available:
            return None
        rows = []
        for a, b in available:
            union = ancestors[a] | ancestors[b]
            rows.append((len(union), len(union & weak), max(depth[a], depth[b]), [a, b]))
        count, uncertain, level, pair = min(rows)
        return dict(stage=stage, sphere_ancestor_count=count,
                    no_fixed_gram_ancestor_count=uncertain, sphere_depth=level, pair=pair)

    first = first_constraint(0)
    for ordinal, step in enumerate(lowered['numerical_steps']):
        if check_deadline is not None: check_deadline()
        support = set(step['anchors'])
        if step['kind'] == 'contact': support.add(step['center'])
        level = max(depth[v] for v in support)
        union = set().union(*(ancestors[v] for v in support))
        if step['kind'] == 'sphere':
            spheres += 1; level += 1; union.add(ordinal)
            if step['noncollinearity']['rule'] not in CL._FIXED_GRAM_RULES: weak.add(ordinal)
            used.update(tuple(sorted((step['vertex'], a))) for a in step['anchors'])
        elif step['kind'] == 'contact':
            contacts += 1; w = step['contact']
            used.update(tuple(sorted((w['rays'][3], a))) for a in (w['center'], w['rays'][0], w['rays'][2]))
        elif step['kind'] == 'panel':
            used.update(tuple(sorted(p)) for p in combinations(faces[step['face']], 2))
        else: raise ValueError('Unknown checked numerical operation')
        for v in step['added']:
            known.add(v); depth[v] = level; ancestors[v] = set(union)
        if first is None: first = first_constraint(ordinal + 1)
    if known != vertices: raise ValueError('Checked numerical lowering lost full-label support')
    return dict(result, partial_fallback=False, finite_binary_steps=spheres,
                max_sphere_dependency_depth=max(depth.values()), no_fixed_gram_spheres=len(weak),
                contact_count=contacts, first_original_constraint=first,
                numerical_lowering_sha256=digest(lowered), original_lowered_plan_sha256=digest(plan))


def rank_pool(faces, pool, *, seed_labels=None, check_deadline=None):
    """Keep every candidate; order full covers, then original partial fallbacks.

    A fixed prefix is already paid for. Costs measure binary dependency only,
    not algebraic degree, actual interval width, existence or expected runtime.
    The caller binds the whole selected source map and the resulting receipt.
    """
    _selected()
    if not faces or any(len(f) < 3 or len(set(f)) != len(f) for f in faces):
        raise ValueError('Original simple face cycles required')
    identity = face_digest(faces)
    if pool.get('faces_sha256', identity) != identity: raise ValueError('Saved pool input changed')
    plans = pool['plans']
    if not isinstance(plans, list): raise ValueError('Expected saved candidate list')
    supplied = None if seed_labels is None else set(seed_labels)
    if supplied is not None and (not supplied or not supplied <= set().union(*map(set, faces))):
        raise ValueError('Invalid fixed-prefix labels')
    records = []
    for index, candidate in enumerate(plans):
        if check_deadline is not None: check_deadline()
        metrics = _metrics(faces, candidate, check_deadline)
        compatible = supplied is None or set(candidate['seed']['reached']) == supplied
        if metrics['full_tail']:
            seed_cost = max(0, metrics['seed_finite_binary_steps'] - 1) if supplied is None else 0
            first = metrics['first_original_constraint']
            # Cost estimate credits the first ambient mirror pair: direct empty
            # covers can transfer through the checked labeled-seed isometry rule.
            # This never skips seed enumeration or the exact isometry check.
            # Each further unpaid binary seed can double the number of covers.
            # Charge that multiplicity in the dependency-depth proxy as well:
            # log2(2**seed_cost * 2**tail_depth) = seed_cost + tail_depth.
            # Supplied fixed prefixes have already paid their seed cost.
            # Enumerated binary work first, then propagation depth. A weak
            # Gram count is only a tie-breaker: it does not measure conditioning
            # on the actual parameter cells. Geometric fixes belong in the
            # evaluator, not in a preference that multiplies the search domain.
            # Among covers with the same binary work estimate, prefer an
            # original closure constraint reached through fewer successive
            # sphere roots. Contradiction can then precede the longest tail.
            # A count of weak Gram certificates does not measure actual
            # conditioning and no longer breaks otherwise equal choices.
            score = [False, seed_cost + metrics['finite_binary_steps'],
                     seed_cost + (first['sphere_depth'] if first else metrics['finite_binary_steps'] + 1),
                     seed_cost + metrics['max_sphere_dependency_depth'], index]
        else:
            score = [True, 0, 0, 0, 0, index]
        records.append(dict(candidate_index=index, candidate_sha256=digest(candidate),
            compatible_seed_labels=compatible, metrics=metrics, score=score, seed_cost_included=supplied is None))
    ordered = sorted((r for r in records if r['compatible_seed_labels']), key=lambda r: r['score'])
    return dict(schema=SCHEMA, faces_sha256=identity, pool_sha256=digest(pool),
        candidate_count=len(plans), compatible_count=len(ordered), records=records,
        ordered_indices=[r['candidate_index'] for r in ordered],
        selected_index=ordered[0]['candidate_index'] if ordered else None,
        initial_pool_seed_cost_included=supplied is None, cost_only=True,
        candidates_discarded=0, classification_complete=False,
        scope='Independent necessary covers. All original candidates, seeds, signs and constraints remain; no timing guarantee.')
