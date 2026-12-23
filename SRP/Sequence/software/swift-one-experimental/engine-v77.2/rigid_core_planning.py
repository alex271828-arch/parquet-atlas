"""Discover smaller metric cores with complete finite reconstruction metadata.

This module does NOT assert rigidity, existence, or finite realizability. Every
original placement restricts to every proposed core. A complete core enumerator
followed by all signs of the stored finite extension and all original checks
therefore covers the original piece. An open core branch stays open.

Discovery uses only face cycles and the existing structural finite-extension
rules. Counts are ranking heuristics, never mathematical dimension claims.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json

import closure_planning
import structural


def _vertices(faces):
    return set().union(*map(set, faces)) if faces else set()


def _supplied(faces, ids):
    """Keep all prescriptions, including conflicting ones, independently."""
    out = defaultdict(list)
    for fi in ids:
        face = faces[fi]
        for a, b in combinations(range(len(face)), 2):
            key = (tuple(sorted((face[a], face[b]))), structural.chord(len(face), b-a))
            out[key].append(fi)
    return out


def metric_triangle_prune(faces, face_ids):
    """Remove a triangle only if its three exact unit chords remain supplied.

These are metric redundancies. The original triangle's embedding obligations
are always retained for final checking. Final witnesses refer directly to
retained faces, not to another removed triangle.
"""
    kept = set(face_ids)
    removed = []
    for fi in sorted(kept, reverse=True):
        face = faces[fi]
        if len(face) != 3:
            continue
        other = _supplied(faces, sorted(kept - {fi}))
        if all((tuple(sorted(pair)), (1, 1)) in other for pair in combinations(face, 2)):
            kept.remove(fi)
            removed.append(fi)
    supplied = _supplied(faces, sorted(kept))
    records = []
    for fi in sorted(removed):
        witnesses = []
        for pair in combinations(faces[fi], 2):
            pair = tuple(sorted(pair))
            uses = supplied.get((pair, (1, 1)))
            if not uses:
                raise AssertionError('A removed triangle lost a necessary metric witness')
            witnesses.append(dict(pair=list(pair), squared_chord=[1, 1], face_id=uses[0]))
        records.append(dict(face_id=fi, witnesses=witnesses,
                            embedding_check_retained=True))
    return sorted(kept), records


def candidate(faces, removed_vertices=(), source_face=None):
    """Propose a core, or return None if its original finite tail is unsupported.

Face indices here always refer to the complete original input piece. Labels
are never renumbered. source_face is discovery provenance, not an assumption.
"""
    faces = [list(f) for f in faces]
    removed = set(removed_vertices)
    allv = _vertices(faces)
    if not removed <= allv:
        raise ValueError('Unknown removed vertex')
    induced = [i for i, f in enumerate(faces) if not removed.intersection(f)]
    if not induced:
        return None
    ids, redundant = metric_triangle_prune(faces, induced)
    core_faces = [faces[i] for i in ids]
    known = _vertices(core_faces)
    if not known:
        return None
    data = structural.prepare(faces)
    base = ids[0]
    tail = structural.from_base(faces, base, data, initial_known=known)
    if not tail['complete']:
        return None
    edges = {tuple(sorted((a, b))) for f in core_faces for a, b in zip(f, f[1:]+f[:1])}
    heuristic = len(edges) + sum(2*len(f)-6 for f in core_faces)
    omitted = sorted(set(range(len(faces))) - set(ids))
    return dict(
        schema='finite-extension-metric-core-candidate-v1',
        input_face_sha256=sha256(json.dumps(faces, separators=(',', ':')).encode()).hexdigest(),
        core_face_ids=ids, core_faces=core_faces, core_vertices=sorted(known),
        requested_removed_vertices=sorted(removed), omitted_vertices=sorted(allv-known),
        source_face=source_face, metric_redundant_triangles=redundant,
        omitted_face_ids=omitted, finite_extension=tail,
        original_vertex_labels=sorted(allv), label_map='identity',
        ranking_only=dict(vertices=len(known), faces=len(core_faces),
                          constraint_count=heuristic,
                          coordinate_count=3*len(known)-6),
        reconstruction_obligations=dict(
            original_faces='all', original_face_ids=list(range(len(faces))),
            retain_all_binary_signs=True, retain_singular_or_continuous_core_branches=True,
            check_omitted_faces=True, check_injectivity=True,
            full_body_admissibility_after_assembly=True),
        conclusion='candidate only; no rigidity, finiteness, or realization conclusion')


def discover(faces, max_removed=2):
    """Bounded generic discovery; omission sizes affect search cost, not soundness."""
    faces = [list(f) for f in faces]
    seeds = {(): None}
    for fi, face in enumerate(faces):
        # Leave at least three original polygon vertices for its affine recovery.
        for count in range(1, min(max_removed, len(face)-3)+1):
            for removed in combinations(sorted(face), count):
                seeds.setdefault(removed, fi)
    result = []
    seen = set()
    for removed, source in sorted(seeds.items()):
        item = candidate(faces, removed, source)
        if item is None:
            continue
        key = tuple(item['core_face_ids'])
        if key in seen:
            continue
        seen.add(key)
        result.append(item)
    result.sort(key=lambda x: (len(x['core_vertices']), len(x['core_faces']),
                               x['finite_extension']['binary_steps'], x['core_face_ids']))
    return result


def one_parameter_probe(faces):
    """Inspect every existing seed/circle/hinged-face recipe, without solving it."""
    data = structural.prepare(faces)
    rows = []
    for base in range(len(faces)):
        seed = structural.from_base(faces, base, data)
        for parameter in closure_planning.candidates(faces, seed, data):
            tail = structural.from_base(faces, base, data,
                initial_known=set(seed['reached']) | set(parameter['added']))
            equations = closure_planning.closures(faces, data, seed, parameter, tail['steps'])
            rows.append(dict(base=base, parameter=parameter,
                             reached=tail['reached'], complete=tail['complete'],
                             closures=sum(len(c['equations']) for c in equations),
                             closure_stages=equations))
    return dict(bases=len(faces), candidates=len(rows),
                finite_bases=sum(structural.from_base(faces, b, data)['complete'] for b in range(len(faces))),
                with_closure=sum(bool(x['closures']) for x in rows),
                complete_with_closure=sum(x['complete'] and bool(x['closures']) for x in rows),
                maximum_reached=max((len(x['reached']) for x in rows), default=0),
                closure_candidates=[x for x in rows if x['closures']],
                all_reached_sets=sorted({tuple(x['reached']) for x in rows}),
                scope='existing recipes only; failure does not prove absence of one-parameter mathematics')
