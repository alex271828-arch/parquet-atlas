"""Independent rigid components with exhaustive labelled realization banks.

Discovery is a strategy choice: it need not discover every useful patch. Once
one patch is chosen, its bank MUST cover every admissible realization, including
both handednesses. Failure to certify a bank is never a geometric exclusion.
All coordinates here are local; no Atlas or prior whole-body realization is read.
"""
from collections import Counter
from functools import lru_cache
import time

from .arithmetic import Undecided
from .result_contracts import require_complete
from .growth import boundary_options, finite_vertex
from .polynomial import gauge_polygon
from .seeds import corona_patterns, corona_scalars, corona_coordinates
from .visibility import certify_embedding as certify, compact


def _emit(progress, event, **payload):
    if progress is not None:
        progress(event, payload)


def valence_profile(faces):
    """Use graph degree, not number of incident faces or polygon size."""
    neighbors = {}
    for face in faces:
        for u, v in zip(face, face[1:] + face[:1]):
            neighbors.setdefault(u, set()).add(v)
            neighbors.setdefault(v, set()).add(u)
    degrees = {v: len(adjacent) for v, adjacent in neighbors.items()}
    return dict(vertex_degrees=degrees,
                degree_counts=dict(sorted(Counter(degrees.values()).items())),
                degree_five_only=bool(degrees) and all(d == 5 for d in degrees.values()))


@lru_cache(None)
def _scalar_bank(n):
    return tuple(corona_scalars(n))


def _allowed_regions(faces, allowed):
    """Combinatorial connected regions under vertex incidence."""
    remaining = set(allowed)
    result = []
    while remaining:
        seed = min(remaining)
        region = {seed}
        vertices = set(faces[seed])
        remaining.remove(seed)
        while True:
            adjacent = {i for i in remaining if vertices.intersection(faces[i])}
            if not adjacent:
                break
            region.update(adjacent)
            vertices.update(v for i in adjacent for v in faces[i])
            remaining.difference_update(adjacent)
        result.append((region, vertices))
    return result


def _filter_bank(bank, faces, ids, arithmetic, exclusions, stage):
    accepted = []
    for pose in bank:
        cert = certify(pose['points'], faces, ids, arithmetic)
        if cert['status'] == 'excluded':
            exclusions.append(dict(pose=pose['id'], stage=stage,
                                   certificate=compact(cert)))
        elif cert['status'] == 'certified':
            normalized = {v: tuple(arithmetic.simplify(x) for x in xyz)
                          for v, xyz in pose['points'].items()}
            accepted.append(dict(pose, points=normalized, geometry=compact(cert),
                                 center=cert.get('center_rational')))
        else:
            raise Undecided('Independent component geometry unresolved: ' +
                            cert.get('reason', cert['status']))
    return accepted


def grow_piece(faces, face_indices, points, arithmetic, progress=None, *,
               pose_id='piece', center=None, geometry=None, max_poses=256,
               deadline=None, regional_growth=True):
    """Exhaust every finite direct augmentation of one rigid realization.

    Each branch selects its own first available finite star and continues to
    saturation. Growth may overlap any other independently realized piece:
    those shared labels become alignment constraints in the assembly solver.
    No coordinates from another component are borrowed or fixed here.
    ``regional_growth=False`` limits this strategy to direct stars; the exact
    saturated rigid piece remains available for the ordinary assembly route.
    """
    ids = sorted(set(face_indices))
    if set(points) != {v for i in ids for v in faces[i]}:
        raise ValueError('A component must realize exactly its selected vertices')
    queue = [dict(id=pose_id, points=points, face_indices=ids, center=center,
                  geometry=geometry)]
    finished, exclusions, history = [], [], []
    try:
        while queue:
            if deadline is not None and time.monotonic() >= deadline:
                raise Undecided('Independent component discovery time allowance exhausted')
            item = queue.pop()
            ids, p = item['face_indices'], item['points']
            if not item.get('geometry') or item['geometry'].get('status') != 'certified':
                kept = _filter_bank([item], faces, ids, arithmetic, exclusions,
                                    'component geometry')
                if not kept:
                    continue
                item = kept[0]
                p = item['points']
            chosen = None
            for option in boundary_options(faces, ids):
                try:
                    result = finite_vertex(p, faces, ids, option, arithmetic)
                except Undecided:
                    # A different direct construction may still work. If none
                    # does, keep this exact rigid piece for component assembly.
                    continue
                if result['status'] == 'finite':
                    require_complete(result, 'Finite component star')
                    chosen = option, result
                    break
            if chosen is None:
                if not regional_growth:
                    finished.append(item)
                    continue
                from .circle_chain import try_circle_chain
                regional = try_circle_chain(p, faces, ids, arithmetic,
                    lambda event, **payload: _emit(progress, event, **payload))
                if regional is None:
                    finished.append(item)
                    continue
                require_complete(regional, 'Finite regional component closure')
                chosen = (dict(vertex=None,
                               missing_faces=sorted(set(regional['face_indices'])-set(ids))),
                          regional)
            option, result = chosen
            new_ids = sorted(set(ids) | set(option['missing_faces']))
            candidates = [dict(id=item['id']+'/'+str(child.get('id','u')),
                               points=child['points'], face_indices=new_ids,
                               center=item.get('center')) for child in result['poses']]
            kept = _filter_bank(candidates, faces, new_ids, arithmetic, exclusions,
                                'finite component growth')
            record = dict(branch=item['id'], pivot=option['vertex'],
                          added_faces=list(option['missing_faces']),
                          metric_placements=len(candidates),
                          metric_exclusions=len(result.get('failures', [])),
                          surviving_placements=len(kept), faces=len(new_ids),
                          vertices=len({v for i in new_ids for v in faces[i]}))
            history.append(record)
            _emit(progress, 'component finite growth', **record)
            queue.extend(reversed(kept))
            if max_poses is not None and len(queue)+len(finished) > max_poses:
                raise Undecided('Independent component pose allowance exhausted')
    except Undecided as error:
        return dict(status='undecided', exhaustive=False, poses=[],
                    face_indices=list(face_indices), reason=str(error),
                    history=history, exclusions=exclusions)
    common = sorted(set.intersection(*(set(p['face_indices']) for p in finished))) if finished else sorted(face_indices)
    return dict(status='finite' if finished else 'empty', exhaustive=True,
                face_indices=common, poses=finished, history=history,
                exclusions=exclusions)


def grow_bank(faces, face_indices, poses, arithmetic, *, allowed_faces=None,
              progress=None, max_poses=256, deadline=None, regional_growth=True):
    """Saturate every branch independently, retaining its own grown face set.

    ``allowed_faces`` is accepted for compatibility but deliberately imposes no
    growth restriction: only discovery of the seed is vertex-disjoint. A finite
    attachment cannot be suppressed merely because another piece has that label.
    """
    all_poses, history, exclusions = [], [], []
    try:
        bank = _filter_bank(poses, faces, face_indices, arithmetic, exclusions,
                            'seed geometry')
    except Undecided as error:
        return dict(status='undecided', exhaustive=False, poses=[],
                    face_indices=list(face_indices), reason=str(error),
                    history=history, exclusions=exclusions)
    for pose in bank:
        result = grow_piece(faces, pose.get('face_indices',face_indices), pose['points'],
                            arithmetic, progress, pose_id=pose['id'],
                            center=pose.get('center'), geometry=pose.get('geometry'),
                            max_poses=max_poses, deadline=deadline,
                            regional_growth=regional_growth)
        history.extend(result['history'])
        exclusions.extend(result['exclusions'])
        if not result['exhaustive']:
            return dict(result, poses=[], history=history, exclusions=exclusions)
        require_complete(result, 'Saturated component', flag='exhaustive')
        all_poses.extend(result['poses'])
        if max_poses is not None and len(all_poses) > max_poses:
            return dict(status='undecided', exhaustive=False, poses=[],
                        face_indices=list(face_indices),
                        reason='Independent component pose allowance exhausted',
                        history=history, exclusions=exclusions)
    common = sorted(set.intersection(*(set(p['face_indices']) for p in all_poses))) if all_poses else sorted(face_indices)
    return dict(status='finite' if all_poses else 'empty', exhaustive=True,
                face_indices=common,
                vertex_labels=sorted({v for p in all_poses for v in p['points']}) if all_poses else
                              sorted({v for i in face_indices for v in faces[i]}),
                poses=all_poses, history=history, exclusions=exclusions,
                proof=dict(seed_bank='Complete labelled metric seed bank',
                           growth='Every branch independently saturates exhaustive finite direct stars; each pose stores its own face indices',
                           regional_growth=regional_growth,
                           geometry='Only certified proper-embedding failures removed; star centre tested at closure',
                           mirrors='Both handednesses retained; no floating-component mirror quotient'))


def discover(faces, current_ids, fixed_points, arithmetic, progress=None, options=None,
             *, regional_growth=True):
    """Find a useful independent component without fixing its absolute pose.

    ``fixed_points`` supplies blocked labels; values may come from different
    local coordinate frames. No seed face may touch any blocked label; subsequent finite growth may overlap.
    The first useful complete bank is enough: seed choices are strategies,
    not branches of the whole-body realization space. A regular single face
    supplies a complete rigid seed when no analytic corona is available.

    Options: max_seeds (default 8), max_poses (default 256), max_seconds (soft
    discovery budget checked between exact operations), allow_single_face
    (default True). A limit never truncates a returned pose bank.
    """
    faces = [list(f) for f in faces]
    options = dict(options or {})
    blocked = set(fixed_points)
    if any(v not in blocked for i in current_ids for v in faces[i]):
        raise ValueError('Current component face vertices must be blocked')
    vertices = {v for face in faces for v in face}
    unassigned = vertices - blocked
    allowed = {i for i, face in enumerate(faces) if not blocked.intersection(face)}
    base = dict(components=[], allowed_faces=sorted(allowed),
                unassigned_vertices=sorted(unassigned), trials=[])
    if not allowed:
        return dict(base, status='none', reason='No face is vertex-disjoint from existing components')
    regions = _allowed_regions(faces, allowed)
    region_of = {i: (region, verts) for region, verts in regions for i in region}
    patterns = [p for p in corona_patterns(faces) if set(p['face_indices']) <= allowed]
    patterns.sort(key=lambda p: (-len(region_of[p['face_indices'][0]][1]),
                                max(p['polygon_sizes']), p['face_indices']))
    proposals = [('corona', p) for p in patterns]
    if options.get('allow_single_face', True):
        # A planar regular polygon has one SO(3)-orbit of labelled poses:
        # reflection through its own plane fixes every point, so no distinct
        # mirror pose is omitted by this single planar gauge.
        fallback = sorted(allowed, key=lambda i: (-len(region_of[i][1]), -len(faces[i]), i))
        proposals.extend(('face', i) for i in fallback)
    limit = options.get('max_seeds', 8)
    deadline = None if options.get('max_seconds') is None else time.monotonic()+options['max_seconds']
    best = None
    for number, (kind, proposal) in enumerate(proposals):
        if limit is not None and number >= limit:
            break
        if deadline is not None and time.monotonic() >= deadline:
            break
        if kind == 'corona':
            ids = proposal['face_indices']
            bank = [dict(id=p['id'], points=corona_coordinates(faces, proposal, p))
                    for p in _scalar_bank(proposal['polygon_sizes'][2])]
            seed_proof = 'Complete analytic 5/5/n six-face corona; docs/SEED-PROOF.txt'
        else:
            ids = [proposal]
            bank = [dict(id='polygon', points=gauge_polygon(faces[proposal]))]
            seed_proof = 'One regular polygon fixed as a local Euclidean gauge'
        _emit(progress, 'component seed', kind=kind, face_indices=ids,
              metric_placements=len(bank), blocked_vertices=len(blocked))
        result = grow_bank(faces, ids, bank, arithmetic, allowed_faces=allowed,
                           progress=progress, max_poses=options.get('max_poses', 256),
                           deadline=deadline, regional_growth=regional_growth)
        trial = dict(kind=kind, seed_faces=list(ids), status=result['status'],
                     reason=result.get('reason'), faces=len(result['face_indices']),
                     poses=len(result['poses']))
        base['trials'].append(trial)
        if result['status'] == 'undecided':
            continue
        require_complete(result, 'Independent component discovery', flag='exhaustive')
        component = dict(result, id='component-' + '-'.join(map(str, result['face_indices'])),
                         seed_faces=list(ids), seed_kind=kind,
                         seed_metric_placements=len(bank))
        component['proof']['seed_bank'] = seed_proof
        if result['status'] == 'empty':
            return dict(base, status='empty', components=[component],
                        reason='A prescribed independent subfragment has no admissible realization')
        if best is None or (len(component['vertex_labels']), len(component['face_indices'])) > (
                len(best['vertex_labels']), len(best['face_indices'])):
            best = component
        # Reaching its whole combinatorial region cannot be improved by another
        # seed in the same region. Returning any complete bank preserves every
        # whole-body completion; finding all possible decompositions is needless.
        region, region_vertices = region_of[ids[0]]
        if region <= set(component['face_indices']) or kind == 'face':
            break
    if best is not None:
        return dict(base, status='finite', components=[best],
                    reason='Complete independent component bank found')
    unknown = any(t['status'] == 'undecided' for t in base['trials'])
    return dict(base, status='undecided' if unknown else 'none',
                reason='Independent component trials unresolved' if unknown else
                       'No complete independent component bank found within discovery strategy')
