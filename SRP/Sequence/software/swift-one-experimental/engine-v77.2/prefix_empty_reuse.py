"""Reuse only a directly proved empty island under exact labeled congruence.

Same labels and every known squared distance give a Euclidean isometry between
the partial placements. It extends to ambient R^3, so it bijects all original
admissible completions. Reflections are allowed for this absence-only rule.
No positive body, unfinished search, or child-prefix cover can be a source.
"""
from hashlib import sha256
from itertools import combinations
import json
from time import monotonic
import prefix_cover


def signature(prefix,deadline=None):
    import runtime
    from one_parameter import metric
    if prefix.get('prefix_sha256')!=prefix_cover.digest(prefix['points']):raise ValueError('Changed fixed-prefix coordinates')
    points=runtime.unpack(prefix['points']);labels=sorted(points)
    if not labels or labels!=prefix['known']:raise ValueError('Invalid fixed-prefix label association')
    distances=[]
    for a,b in combinations(labels,2):
        if deadline is not None and monotonic()>=deadline:raise TimeoutError('Partial metric comparison allowance')
        distances.append(metric.norm(metric.sub(points[a],points[b])).text())
    metric_record=dict(vertex_order=labels,squared_distances_exact=distances)
    return dict(metric_record,metric_sha256=prefix_cover.digest(metric_record))


def register_empty(faces,prefix,source_job,source_state_bytes,source_cover_bytes,reference,deadline=None,*,artifact_directory=None,caller_binding=None):
    """Return a data-only direct-empty source, or None for a nonempty/open job.

    Trusted internal API: the caller must first validate the outer island
    tree's input/source/runtime binding and this job's ancestry. This helper
    checks its direct parameter-cover accounting, not arbitrary proof JSON.
    Persisted records must be rebuilt or checked against those same committed
    source bytes when the containing tree is resumed.
    A source must have a committed direct parameter cover, never another reused
    emptiness record. No exact geometry/solver operation is replayed.
    """
    if (not isinstance(source_job,dict)or source_job.get('status')!='decided'or
        source_job.get('children')or source_job.get('open')!=0):return None
    cover=json.loads(source_cover_bytes)
    if cover.get('cover_complete')is not True or cover.get('prefixes')or cover.get('bodies')or cover.get('open'):return None
    state=json.loads(source_state_bytes);face_hash=prefix_cover.face_digest(faces)
    if (cover.get('faces_sha256')!=face_hash or state.get('faces_sha256')!=face_hash or
        source_job.get('cover',{}).get('cover_complete')is not True or
        source_job['cover'].get('sha256')!=sha256(source_cover_bytes).hexdigest()or
        cover.get('parent',{}).get('sha256')!=sha256(source_state_bytes).hexdigest()):
        raise ValueError('Empty source input or committed cover association changed')
    seeds=state.get('seeds',[]);seed_coverage=state.get('seed_coverage',{})
    if (len(seeds)!=1 or seeds[0].get('points')!=prefix['points']or
        state.get('plan',{}).get('external_prefix_sha256')!=prefix['prefix_sha256']or
        seed_coverage.get('kind')!='external_exact_prefix'or seed_coverage.get('prefix_sha256')!=prefix['prefix_sha256']):
        raise ValueError('Empty source belongs to a different fixed prefix')
    rebuilt=prefix_cover.extract(faces,state,cover['parent'],validate_exact=False,artifact_directory=artifact_directory,caller_binding=caller_binding)
    if prefix_cover.digest(rebuilt)!=prefix_cover.digest(cover):raise ValueError('Empty source lacks exact root/sign coverage accounting')
    if reference is None:raise ValueError('Committed empty-source reference required')
    metric=signature(prefix,deadline)
    return dict(kind='direct_empty_prefix_cover',faces_sha256=face_hash,source_prefix_sha256=prefix['prefix_sha256'],
                source_state_sha256=sha256(source_state_bytes).hexdigest(),source_cover_sha256=sha256(source_cover_bytes).hexdigest(),
                source_reference=json.loads(json.dumps(reference)),**metric)


def lookup(faces,prefix,records,deadline=None):
    """Return an exact emptiness proof or None; a timeout never excludes."""
    began=monotonic();face_hash=prefix_cover.face_digest(faces)
    candidates=[r for r in records if r.get('kind')=='direct_empty_prefix_cover'and r.get('faces_sha256')==face_hash and r.get('vertex_order')==prefix['known']]
    if not candidates:return None
    metric=signature(prefix,deadline)
    source=next((r for r in candidates if r['squared_distances_exact']==metric['squared_distances_exact']),None)
    if source is None:return None
    if source['metric_sha256']!=metric['metric_sha256']:raise ValueError('Exact prefix metric/hash disagreement')
    return dict(excluded=True,rule='empty_same_labeled_prefix_isometry',faces_sha256=face_hash,
                target_prefix_sha256=prefix['prefix_sha256'],source_prefix_sha256=source['source_prefix_sha256'],
                vertex_order=metric['vertex_order'],squared_distance_count=len(metric['squared_distances_exact']),metric_sha256=metric['metric_sha256'],
                squared_distances_exact=metric['squared_distances_exact'],
                source_state_sha256=source['source_state_sha256'],source_cover_sha256=source['source_cover_sha256'],
                source_reference=source['source_reference'],isometry_may_reverse_orientation=True,
                scope='Absence only; no partial placement or positive body is accepted',seconds=monotonic()-began)
