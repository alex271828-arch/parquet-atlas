"""Discover independent pieces without assuming that their realizations are rigid.

This is a sufficient construction-selection rule on an arbitrary regular-face
list.  A whole-body realization restricts to each vertex-induced piece.  If the
piece enumerators subsequently prove their lists complete, placing every pair
of listed pieces in every relative position satisfying ALL connecting faces
covers the original body.  Discovery itself proves neither finite rigidity nor
existence.  Singular/continuous piece branches must remain open in enumeration.

Only existing certified finite-extension rules are used.  A candidate reached
set from the whole input is merely a discovery hint: its construction is rebuilt
using only faces wholly contained in that set.  Thus a connecting face cannot
silently supply a distance or a hinge to an independent piece.

Failure to find a supported bipartition returns None, not an emptiness result.
No case identifiers, numerical coordinates, ranks, or presumed symmetries enter.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

import closure_planning
import structural


def _seeds(faces, data):
    """Distinct maximal finite prefixes, preserving a witness for each."""
    seen = set()
    for base in sorted(range(len(faces)), key=lambda i: (-len(faces[i]), i)):
        seed = structural.from_base(faces, base, data)
        key = tuple(seed['reached'])
        if key not in seen:
            seen.add(key)
            yield seed


def _supported(construction):
    if construction['route'] == 'finite':
        return True
    best = construction.get('best')
    return bool(best and best['tail']['complete'] and best['closures'])


def _piece_plan(faces, deadline=None):
    """Find a complete finite tail with a closure; do not assert isolated roots."""
    if deadline is not None and monotonic() >= deadline:
        return None
    preferred = closure_planning.plan(faces)
    if deadline is not None and monotonic() >= deadline:
        return None
    if _supported(preferred):
        return preferred
    data = structural.prepare(faces)
    seen = {tuple(preferred['seed']['reached'])}
    for seed in _seeds(faces, data):
        if deadline is not None and monotonic() >= deadline:
            return None
        key = tuple(seed['reached'])
        if key in seen:
            continue
        seen.add(key)
        trial = closure_planning.plan(faces, seed)
        if deadline is not None and monotonic() >= deadline:
            return None
        if _supported(trial):
            return trial
    return None


def _boundary_cycles(faces):
    """Combinatorial cycles only: no planarity or regularity is inferred."""
    uses = defaultdict(int)
    for face in faces:
        for a, b in zip(face, face[1:] + face[:1]):
            uses[tuple(sorted((a, b)))] += 1
    boundary = {edge for edge, count in uses.items() if count == 1}
    neighbors = defaultdict(set)
    for a, b in boundary:
        neighbors[a].add(b)
        neighbors[b].add(a)
    if any(len(adjacent) != 2 for adjacent in neighbors.values()):
        return None
    remaining = set(neighbors)
    cycles = []
    while remaining:
        start = min(remaining)
        cycle = [start]
        previous, current = start, min(neighbors[start])
        while current != start:
            if current not in remaining or current in cycle:
                return None
            cycle.append(current)
            previous, current = current, next(v for v in neighbors[current] if v != previous)
        remaining.difference_update(cycle)
        cycles.append(cycle)
    return cycles


def plan(faces, deadline=None):
    """Return a supported vertex-disjoint two-piece cover, or None.

    Each piece contains all original faces on its vertex set.  Face indices in
    ``construction`` refer to that piece's local ``faces`` list; ``face_ids``
    maps them back to the input.  Original vertex labels are unchanged.
    ``connecting_chords`` includes even within-piece chords supplied by a
    connecting face, and preserves conflicting prescriptions separately.
    """
    start = monotonic()
    if deadline is not None and start >= deadline:
        return None
    faces = [list(face) for face in faces]
    data = structural.prepare(faces)
    all_vertices = frozenset(data['vertices'])
    if len(all_vertices) < 6:
        return None
    seeds = []
    for seed in _seeds(faces, data):
        if deadline is not None and monotonic() >= deadline:
            return None
        if seed['complete']:
            return None  # The existing zero-parameter route already covers it.
        seeds.append(seed)

    reached_sets = {frozenset(seed['reached']) for seed in seeds}
    initial_sets = set()
    tails_tested = 0
    for seed in seeds:
        if deadline is not None and monotonic() >= deadline:
            return None
        for parameter in closure_planning.candidates(faces, seed, data):
            if deadline is not None and monotonic() >= deadline:
                return None
            initial = frozenset(seed['reached']) | frozenset(parameter['added'])
            if initial in initial_sets:
                continue
            initial_sets.add(initial)
            tail = structural.from_base(faces, seed['base_face'], data,
                                        initial_known=initial)
            tails_tested += 1
            if tail['complete']:
                # Preserve the established whole-body one-parameter route.
                # A decomposition is an additional coverage route only when
                # no existing finite/one-parameter construction covers it.
                return None
            reached_sets.add(frozenset(tail['reached']))

    # A hint and its complement define the same bipartition.  Prefer substantial
    # pieces with few connecting faces; this ranking has no mathematical force.
    partitions = {}
    face_sets = list(map(frozenset, faces))
    for reached in reached_sets:
        if deadline is not None and monotonic() >= deadline:
            return None
        complement = all_vertices - reached
        if min(len(reached), len(complement)) < 3:
            continue
        sides = sorted((tuple(sorted(reached)), tuple(sorted(complement))))
        key = tuple(sides)
        if key in partitions:
            continue
        ids = [[i for i, face in enumerate(face_sets) if face <= set(side)]
               for side in sides]
        if any(not group or set().union(*(face_sets[i] for i in group)) != set(side)
               for side, group in zip(sides, ids)):
            continue
        connecting = sorted(set(range(len(faces))) - set(ids[0]) - set(ids[1]))
        if not connecting:
            continue
        score = (-min(map(len, sides)), len(connecting), key)
        partitions[key] = (score, sides, ids, connecting)

    planned = {}
    partitions_tested = 0
    for _, sides, ids, connecting in sorted(partitions.values()):
        if deadline is not None and monotonic() >= deadline:
            return None
        partitions_tested += 1
        pieces = []
        for side, face_ids in zip(sides, ids):
            if side not in planned:
                subfaces = [faces[i] for i in face_ids]
                planned[side] = _piece_plan(subfaces, deadline)
            construction = planned[side]
            if construction is None:
                break
            subfaces = [faces[i] for i in face_ids]
            pieces.append(dict(vertices=list(side), face_ids=face_ids,
                               faces=subfaces, construction=construction,
                               boundary_cycles=_boundary_cycles(subfaces)))
        if len(pieces) != 2:
            continue
        if deadline is not None and monotonic() >= deadline:
            return None

        owner = {v: i for i, side in enumerate(sides) for v in side}
        chord_sources = defaultdict(list)
        for fi in connecting:
            face = faces[fi]
            for a, b in combinations(range(len(face)), 2):
                pair = tuple(sorted((face[a], face[b])))
                chord_sources[(pair, structural.chord(len(face), b-a))].append(fi)
        chords = [dict(pair=list(pair), squared_chord=list(chord),
                       face_ids=source_ids, cross_piece=owner[pair[0]] != owner[pair[1]])
                  for (pair, chord), source_ids in sorted(chord_sources.items())]
        for piece in pieces:
            own = set(piece['vertices'])
            piece['attachment_vertices'] = sorted(own & set().union(*(face_sets[i] for i in connecting)))
        return dict(route='independent_piece_candidate', pieces=pieces,
                    connecting_face_ids=connecting,
                    connecting_faces=[faces[i] for i in connecting],
                    connecting_chords=chords,
                    chord_conflicts=data['conflicts'],
                    input_face_sha256=sha256(json.dumps(faces, separators=(',', ':')).encode()).hexdigest(),
                    seeds_tested=len(seeds), tails_tested=tails_tested,
                    partitions_tested=partitions_tested,
                    seconds=monotonic()-start,
                    scope='Independent construction candidates only. Complete piece enumeration, every relative placement, and whole-body admissibility are still required; no symmetry quotient is applied.')
    # Only a final legacy planning failure reaches this additional route.
    # Earlier finite/one-parameter returns and existing partitions keep priority.
    return _proper_extension_fallback(faces, deadline)


def _proper_extension_fallback(faces, deadline):
    from nongonal_components import candidate, cyclic_isomorphism
    from proper_component_planning import select
    if deadline is not None and monotonic()>=deadline:return None
    hint=candidate(faces)
    if hint is None:return _singleton_proper_fallback(faces,deadline)
    for piece in hint['components']:
        if deadline is not None and monotonic()>=deadline:return None
        construction=_piece_plan(piece['faces'],deadline)
        if construction is not None:
            piece['construction']=construction
            piece['producer_kind']='metric_component_cover'
        else:
            proper=select(piece['faces'])
            if proper is None:return _singleton_proper_fallback(faces,deadline)
            piece.update(producer_kind='proper_extension_component_cover',proper_selection=proper)
        piece['boundary_cycles']=_boundary_cycles(piece['faces'])
    left,right=hint['components']
    if left.get('producer_kind')==right.get('producer_kind')=='proper_extension_component_cover':
        iso=cyclic_isomorphism(left['faces'],right['faces'])
        if iso is not None:right.update(reuse_component=0,isomorphism=iso)
    hint.update(route='independent_piece_candidate',pieces=hint['components'],
        connecting_face_ids=hint['crossing_faces'],connecting_faces=[faces[i]for i in hint['crossing_faces']],
        scope='Every proper full body restricts to the selected component covers; all relative placements and full-body admissibility remain required.')
    return hint


def _singleton_proper_fallback(faces,deadline):
    """Reuse the existing two-parameter cover after older routes fail.

    Restrict every full realization to original core faces, cover every chart
    and sign, reconstruct every finite tail, then check the entire body. No
    combinatorial rigidity claim or polygon-group count is required.
    """
    from proper_component_planning import select_general
    import native_planning
    native=native_planning.select(faces)
    if native.get('supported') and native['plan']['parameter_count']<=1:return None
    proper=select_general(faces,deadline=deadline,native=native)
    if proper is None:return None
    # Preserve a smaller existing exact prefix. This compares actual affine-
    # reduced coordinate counts, not a presumed rigidity or numerical rank.
    # At equal size the two-parameter interval cover is eligible. The gate
    # only schedules work and discards no realization or parameter domain.
    comparison=None
    if native.get('supported'):
        if deadline is not None and monotonic()>=deadline:raise TimeoutError('Core route comparison allowance exhausted')
        import input_field_compiler,constant_rows
        from lifted_closure import Closure
        block=input_field_compiler.compile_local(faces,native['plan'],native['cut']['segment_index'],
            native['cut']['stage'],source_sha256='0'*64)
        system=block.coefficient_system()
        reduced=constant_rows.affine_reduce(system['equations'],block.backend.R,system['points'])
        if reduced['inconsistent']:return None
        try:model=Closure(proper['core']['core_faces'],proper['base_face'])
        except (StopIteration,ValueError,NotImplementedError):return None
        comparison=dict(native_coordinates=len(reduced['active']),core_coordinates=model.n,
            core_equations=len(model.rows),scope='Scheduling only; no rigidity or coverage assertion')
        if model.n>len(reduced['active']):return None
    piece=dict(vertices=sorted({v for face in faces for v in face}),
        face_ids=list(range(len(faces))),faces=faces,
        producer_kind='proper_extension_component_cover',proper_selection=proper,
        boundary_cycles=[],attachment_vertices=[],whole_body=True)
    return dict(route='independent_piece_candidate',pieces=[piece],
        connecting_face_ids=[],connecting_faces=[],connecting_chords=[],
        scheduling_comparison=comparison,
        input_face_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
        scope='One whole-body component: all core charts and signs, finite extensions, original faces and full admissibility remain required; unresolved regions remain OPEN.')


def discover(faces, deadline=None):
    """Coordinator API; deadline is an absolute ``time.monotonic()`` value.

    A deadline exhausted between small planning calls returns None.  The caller
    retains its original route/domain, just as for unsupported decomposition.
    """
    candidate = plan(faces, deadline=deadline)
    if candidate is None:
        return None
    candidate['components'] = [dict(piece, face_indices=piece['face_ids'])
                               for piece in candidate['pieces']]
    candidate['crossing_faces'] = candidate['connecting_face_ids']
    return candidate


PLANNING_RECEIPT='pde-bound-piece-planning-v1'


def _data_hash(value):
    # Label maps acquire string keys when persisted. Hash those durable JSON
    # values, so numeric-key order cannot change a receipt on its first read.
    value=json.loads(json.dumps(value,allow_nan=False))
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def load_prepared(faces,path,*,binding):
    """Read only a completed same-input, same-code planner decision.

    This has the same trusted-producer status as the ordinary bound checkpoint;
    it is never an external construction option or a coverage certificate.
    """
    path=Path(path)
    if not path.exists():return None
    receipt=json.loads(path.read_bytes());bound=json.loads(json.dumps(binding))
    if (receipt.get('schema')!=PLANNING_RECEIPT or receipt.get('binding')!=bound
            or receipt.get('faces_sha256')!=_data_hash(faces)
            or receipt.get('planning_complete')is not True):return None
    if receipt.get('selection_sha256')!=_data_hash(receipt.get('selection')):
        raise ValueError('Bound piece-planning selection hash changed')
    selection=receipt['selection']
    if selection is not None:
        if (selection.get('route')!='independent_piece_candidate'
                or len(selection.get('components',()))not in(1,2)):
            raise ValueError('Invalid bound piece-planning structure')
        for piece in selection['components']:
            ids=piece['face_ids']
            if (any(type(i)is not int or not 0<=i<len(faces)for i in ids)
                    or piece['faces']!=[faces[i]for i in ids]):
                raise ValueError('Bound component does not contain the recorded original faces')
    return receipt


def prepare(faces,path,deadline=None,*,binding):
    """Reuse or persist one route decision; timed-out negatives are not cached."""
    if not isinstance(binding,dict)or not {'input_sha256','source','runtime'}<=set(binding):
        raise ValueError('Full input/source/runtime planning binding required')
    faces=[list(face)for face in faces];path=Path(path)
    previous=load_prepared(faces,path,binding=binding)
    if previous is not None:return previous
    selected=None;finished=False
    try:
        selected=discover(faces,deadline)
        finished=selected is not None or deadline is None or monotonic()<deadline
    except TimeoutError:pass
    receipt=dict(schema=PLANNING_RECEIPT,binding=json.loads(json.dumps(binding)),
        faces_sha256=_data_hash(faces),planning_complete=finished,selection=selected,
        selection_sha256=_data_hash(selected),
        scope='Trusted route planning only; no existence, exclusion or coverage assertion')
    if finished:
        from parameter_attempt import save
        path.parent.mkdir(parents=True,exist_ok=True);save(path,receipt)
    return receipt
