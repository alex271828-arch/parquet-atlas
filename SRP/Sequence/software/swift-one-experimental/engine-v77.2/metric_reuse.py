"""Reuse full geometric admissibility under exact labeled distance equality.

Only register immutable bodies already accepted by the full classifier for the
same prescribed faces. A match returns the unchanged SOURCE representative,
with its original coordinates and pose-specific proof. It never attaches that
proof to the candidate coordinates. Every finite/parameter branch still needs
its ordinary coverage commit; this module excludes no branch or root.
"""
from hashlib import sha256
from itertools import combinations
import json
from time import monotonic

_CACHE={}


def _json(value):return json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()
def _hash(value):return sha256(_json(value)).hexdigest()
def clear_cache():_CACHE.clear()


def _face_cycles(faces):
    def cycle(face):
        f=list(face);r=f[::-1]
        return min(tuple(q[i:]+q[:i]) for q in (f,r) for i in range(len(q)))
    return sorted(cycle(f) for f in faces)


def admissible_record(faces,body,reference):
    """Wrap a caller-established admissible body without reclassifying it.

    ``reference`` must identify its committed source (e.g. branch/root/body id).
    Source objects must remain immutable. Strong references cache body hashing
    without object-id reuse, matching the checkpoint store's immutable contract.
    """
    faces_hash=_hash(faces);key=(id(body),faces_hash);entry=_CACHE.get(key)
    if entry is None:
        geometry=body.get('geometry',{})
        if (geometry.get('proper_embedding') is not True or
            geometry.get('kernel_kind') not in ('strict_feasible','closed_feasible')):
            raise ValueError('Only a fully admissible closed-kernel body can be registered')
        if _face_cycles(geometry.get('oriented_faces',[]))!=_face_cycles(faces):
            raise ValueError('Source body has different prescribed face cycles')
        vertices=sorted(set(v for f in faces for v in f));order=body.get('vertex_order')
        distances=body.get('squared_distances_exact');coordinates=body.get('coordinates_exact')
        if (order!=vertices or not isinstance(distances,list) or len(distances)!=len(order)*(len(order)-1)//2 or
            not all(isinstance(x,str) for x in distances) or not isinstance(coordinates,list) or
            len(coordinates)!=len(order) or any(len(p)!=3 for p in coordinates)):
            raise ValueError('Malformed complete labeled source metric')
        # Stored JSON converts integer map keys (e.g. coordinate_bounds) to
        # strings. Hash that data shape so restored proofs reproduce the hash.
        body_data=json.loads(json.dumps(body,allow_nan=False))
        entry=dict(body=body,faces_sha256=faces_hash,body_sha256=_hash(body_data),
                   metric_sha256=_hash(dict(vertex_order=order,squared_distances_exact=distances)),
                   vertex_order=tuple(order),distances=tuple(distances))
        _CACHE[key]=entry
    elif entry['body'] is not body:
        raise AssertionError('Strong-reference admissibility cache mismatch')
    if reference is None:raise ValueError('A source proof reference is required')
    return dict(entry,reference=json.loads(_json(reference)))


def lookup(faces,points,records,deadline=None):
    """Return None or {body: original accepted representative, proof: reference}.

    Coordinates are compared only through every exact labeled squared distance.
    A deadline raises TimeoutError, never a false nonmatch or rejection. Native
    exact arithmetic additionally needs the enclosing process watchdog.
    """
    began=monotonic();records=list(records)
    if not records:return None
    vertices=sorted(set(v for f in faces for v in f))
    if set(points)!=set(vertices):return None
    if any(len(points[v])!=3 for v in vertices):raise ValueError('Expected three exact coordinates')
    faces_hash=_hash(faces)
    if any(r['faces_sha256']!=faces_hash for r in records):raise ValueError('Admissibility source belongs to different faces')
    candidates=[r for r in records if r['vertex_order']==tuple(vertices)]
    if not candidates:return None
    xyz={v:[x.text() for x in points[v]] for v in vertices};squares={};distances={};signature=[]
    for index,(a,b) in enumerate(combinations(vertices,2)):
        if deadline is not None and monotonic()>=deadline:raise TimeoutError('Exact metric reuse allowance exhausted')
        parts=[]
        for axis in range(3):
            key=tuple(sorted((xyz[a][axis],xyz[b][axis])))
            if key not in squares:
                difference=points[a][axis]-points[b][axis];squares[key]=difference*difference
            parts.append(squares[key])
        key=tuple(sorted(x.text() for x in parts))
        if key not in distances:distances[key]=sum(parts).text()
        value=distances[key];signature.append(value)
        candidates=[r for r in candidates if r['distances'][index]==value]
        if not candidates:return None
    source=candidates[0]
    metric_hash=_hash(dict(vertex_order=vertices,squared_distances_exact=signature))
    if metric_hash!=source['metric_sha256']:raise ArithmeticError('Complete metric equality/hash mismatch')
    proof=dict(rule='complete_labeled_distance_isometry',faces_sha256=faces_hash,
               metric_sha256=metric_hash,source_body_sha256=source['body_sha256'],
               source_body_hash_format='canonical_json_data_v1',
               source_reference=source['reference'],vertex_order=vertices,
               squared_distance_count=len(signature),isometry_may_reverse_orientation=True,
               representative='unchanged admissible source coordinates and geometry',
               candidate_pose_witness_copied=False,seconds=monotonic()-began)
    return dict(body=source['body'],proof=proof)
