"""Optional complete one-circle obstruction, executed inside a bounded worker.

The private v6 constructor covers both circle charts and every sphere sign,
then certifies every surviving selected root.  Each proper root undergoes
exhaustive finite growth against the full target.  Only an empty bank for
every root excludes the caller's anchored branch.  A surviving implicit
frontier is deliberately unsupported in this release; it leaves the original
parent for the ordinary census route.  No coordinate approximation, candidate
number, Atlas record, or incomplete parameter cover proves nonexistence.
"""
import math
import time
import hashlib
import json

import sympy as S

from .solver_runtime import require_supported_z3
from ._island_support.srp_exact.arithmetic import (
    Undecided, encode_points, scalar_is_implicit,
)
from ._island_support.srp_exact.result_contracts import require_complete
from ._island_support.srp_islands.anchored import (
    circuit_proposals, _face_adjacency, _dependent_candidate,
)
from ._island_support.srp_islands.growth import (
    full_vertex_degrees, ordered_starts, interleave_starts, grow_pose,
)


MAX_CANDIDATES = 24


def _candidate_proposals(faces, ids, points):
    """The circuit-only v6 face-frontier scheduler; proposals reject nothing."""
    selected = set(ids)
    white = set(range(len(faces))) - selected
    degrees = full_vertex_degrees(faces)
    starts = ordered_starts(faces, white, degrees)
    proposals, seen, scopes = [], set(), set()

    def add(proposal, radius):
        labels = {v for i in proposal['face_indices'] for v in faces[i]}
        region = tuple(i for i, face in enumerate(faces) if set(face) <= labels)
        if region in seen or not set(region)-selected:
            return
        seen.add(region)
        vertices = sorted({v for i in region for v in faces[i]})
        proposals.append(dict(proposal, kind='circuit', face_indices=list(region),
            placed_vertices=vertices, new_vertices=sorted(set(vertices)-set(points)),
            frontier_radius=radius,
            structural_cost=(len(set(vertices)-set(points)), len(set(region)-selected))))

    adjacency = _face_adjacency(faces, white)
    frontiers = {i: ({i}, {i}) for i in starts}
    radius = 0
    while frontiers:
        following_frontiers = {}
        for starter in starts:
            if starter not in frontiers:
                continue
            reached, edge = frontiers[starter]
            scope = tuple(sorted(selected | reached))
            if scope not in scopes:
                scopes.add(scope)
                local = [faces[i] for i in scope]
                local_ids = [j for j, i in enumerate(scope) if i in selected]
                for proposal in circuit_proposals(local, local_ids, points, MAX_CANDIDATES):
                    add(dict(proposal, face_indices=[scope[j] for j in proposal['face_indices']]), radius)
            following = set.union(*(adjacency[i] for i in edge))-reached if edge else set()
            if following:
                following_frontiers[starter] = (reached | following, following)
        frontiers = following_frontiers
        radius += 1
    for proposal in circuit_proposals(faces, ids, points, MAX_CANDIDATES):
        add(proposal, radius)
    return list(interleave_starts(proposals, starts, faces, degrees,
                                  selected=selected))[:MAX_CANDIDATES]


def _wire(value):
    """Inert exact proof data, never a live implicit context in parent memory."""
    if isinstance(value, dict):
        return {str(key): ({'__island_points__': encode_points(item)}
                if key in ('points', 'fixed_points') and isinstance(item, dict)
                and all(isinstance(label, int) for label in item) else _wire(item))
                for key, item in value.items()}
    if isinstance(value, (tuple, list, set, frozenset)):
        return [_wire(item) for item in value]
    if isinstance(value, S.Basic) or scalar_is_implicit(value):
        return {'__island_scalar__': encode_points({0: (value, 0, 0)})}
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    raise TypeError('Unsupported dependent-circle proof value: ' + type(value).__name__)


def _continue_bank(bank, faces, region, deadline, progress):
    """Every recovered proper placement must have an exhaustive empty future."""
    require_complete(bank, 'Dependent-circle proper root bank')
    continuation = []
    for index, pose in enumerate(bank['poses']):
        if time.monotonic() >= deadline:
            return None, 'Finite continuation allowance exhausted'
        expected = {v for i in region for v in faces[i]}
        if set(pose['points']) != expected:
            raise ValueError('Dependent-circle root has inconsistent face ownership')
        # Vertex labels stay global; the selected compiler's face IDs are local.
        rooted = dict(pose, face_indices=list(region))
        grown = grow_pose(faces, rooted, deadline=deadline,
            target_metric_pruning=True, progress=lambda event, payload: progress(event, **payload))
        require_complete(grown, 'Dependent-circle exhaustive continuation', flag='exhaustive')
        if grown['poses']:
            return None, 'A surviving finite frontier remains; implicit continuation is unsupported'
        continuation.append(dict(root=index, root_id=pose.get('id', str(index)), result=grown))
        progress('dependent circle root excluded', root=index+1, roots=len(bank['poses']),
                 descendant_exclusions=len(grown.get('exclusions', [])))
    return continuation, None


def prove_empty(points, faces, ids, progress=None, seconds=300.0, lane=0, lanes=1):
    """Return a complete empty parent bank or None; call only in run_optional.

    ``seconds`` is a cooperative allowance.  The owning optional worker also
    bounds native calls, discovery, proof encoding and transmission.  This
    function does not spawn a worker itself, export live implicit scalars, or
    consume the input parent.  Unsupported candidates and unfinished roots
    retain the parent and may allow a later candidate within the same budget.
    """
    require_supported_z3()
    if not isinstance(lanes, int) or not isinstance(lane, int) or not 0 <= lane < lanes:
        raise ValueError('Invalid alternative search lane')
    seconds = float(seconds)
    if not math.isfinite(seconds) or seconds <= 0:
        return None
    started = time.monotonic()
    deadline = started + seconds
    faces = [list(face) for face in faces]
    ids = sorted(set(ids))
    if not ids or any(not isinstance(i, int) or not 0 <= i < len(faces) for i in ids):
        raise ValueError('Invalid dependent-circle anchor face indices')
    if set(points) != {v for i in ids for v in faces[i]}:
        raise ValueError('Dependent-circle anchor must exactly own its face vertices')
    fixed = {v: tuple(S.sympify(x) for x in xyz) for v, xyz in points.items()}
    if any(len(xyz) != 3 for xyz in fixed.values()) or any(
            x.free_symbols or x.has(S.Float, S.nan, S.zoo, S.oo, -S.oo)
            or x.is_real is False or x.is_algebraic is False
            for xyz in fixed.values() for x in xyz):
        raise ValueError('Dependent-circle anchor requires exact real algebraic coordinates')

    def emit(event, **payload):
        if progress is not None:
            progress(event, **payload)

    attempts = []
    # Key the exact parent before optional work can fail.  A short strategy
    # timeout then consumes its own allowance rather than the entire shared
    # optional budget; a later call may suppress only this same exact metric.
    from .optional_work import metric_begin, metric_complete
    key_payload = dict(faces=faces, ids=ids, points=encode_points(fixed))
    metric_key = dict(strategy='dependent-circle-parent-v2', lane=lane, lanes=lanes,
        exact_parent_sha256=hashlib.sha256(json.dumps(key_payload, sort_keys=True,
            separators=(',', ':'), allow_nan=False).encode()).hexdigest())
    if not metric_begin(metric_key, allowance=seconds):
        emit('dependent circle fallback', reason='This exact parent and search lane already had an equal or larger allowance')
        return None
    try:
        proposals = _candidate_proposals(faces, ids, fixed)
        emit('dependent circle candidates', count=len(proposals), maximum=MAX_CANDIDATES)
        for ordinal, proposal in enumerate(proposals):
            if ordinal % lanes != lane:
                continue
            if time.monotonic() >= deadline:
                break
            region = proposal['face_indices']
            if not set(ids) <= set(region):
                raise ValueError('Dependent-circle candidate dropped anchored faces')
            local = [faces[i] for i in region]
            local_ids = [j for j, i in enumerate(region) if i in ids]
            records = []
            emit('dependent circle candidate', candidate=ordinal+1, lane=lane, face_indices=region,
                 new_vertices=proposal.get('new_vertices', []))
            bank = _dependent_candidate(local, local_ids, fixed,
                lambda: max(0.0, deadline-time.monotonic()), emit, records)
            attempts.append(dict(candidate=ordinal+1, region_face_indices=region, attempts=records))
            if bank is None:
                continue
            require_complete(bank, 'Dependent-circle accepted bank')
            continuation, reason = _continue_bank(bank, faces, region, deadline, emit)
            if continuation is None:
                emit('dependent circle fallback', reason=reason, candidate=ordinal+1)
                continue
            # Encode after all growth: appended root-context nodes referenced by
            # exact descendant chord certificates are retained in the root bank.
            proof = _wire(dict(format='dependent-circle-parent-exclusion-v1',
                parent_face_indices=ids, fixed_points=fixed, target_faces=faces,
                region_face_indices=region,
                region_face_index_semantics='Bank and construction face IDs index region_face_indices; vertex labels are global',
                bank=bank, continuations=continuation, attempts=attempts,
                complete_root_bank=True, exhaustive_continuation=True,
                conclusion='Every target realization extending this exact anchored parent is excluded'))
            emit('dependent circle parent excluded', proper_roots=len(bank['poses']),
                 face_indices=ids, seconds=time.monotonic()-started)
            metric_complete(metric_key, dict(status='empty', complete=True, poses=[],
                method='dependent one-circle exclusion', exact_parent_sha256=metric_key['exact_parent_sha256']))
            return dict(status='empty', complete=True, poses=[], face_indices=ids,
                        method='dependent one-circle exclusion', proof=proof,
                        failures=[dict(reason='Complete one-circle bank and all finite descendants excluded')],
                        seconds=time.monotonic()-started)
    except Undecided as error:
        emit('dependent circle fallback', reason=str(error))
        return None
    emit('dependent circle fallback', reason='No complete empty dependent-circle continuation was obtained',
         candidates_tried=len(attempts), seconds=time.monotonic()-started)
    return None
