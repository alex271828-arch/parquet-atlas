"""Strict original edge/regular-face piercing, necessary for proper embedding.

No scalar package, exact solver, division, or tolerance is used. The caller
supplies exact or outward scalars whose strict comparisons certify their sign.
The prepared input and original regular convex face hypothesis are caller-bound.
"""
from time import monotonic

SCHEMA='precompile-strict-original-crossing-v1'


def prepare(faces,known_stages):
    """Data-only first-available schedule; each original pair appears once."""
    if not faces or any(len(f)<3 or len(set(f))!=len(f)or any(type(v)is not int for v in f)for f in faces):
        raise ValueError('Normalized original simple face cycles required')
    if not known_stages:raise ValueError('At least one known-label stage required')
    vertices=set().union(*map(set,faces));first={};previous=set()
    for stage,labels in enumerate(known_stages):
        known=set(labels)
        if not previous<=known or not known<=vertices:raise ValueError('Known-label stages must increase within original input')
        for v in known-previous:first[v]=stage
        previous=known
    edges=sorted({tuple(sorted((a,b)))for f in faces for a,b in zip(f,f[1:]+f[:1])})
    grouped=[{}for _ in known_stages]
    for fi,face in enumerate(faces):
        face_set=set(face)
        if not face_set<=set(first):continue
        for edge in edges:
            if face_set&set(edge)or not set(edge)<=set(first):continue
            stage=max(first[v]for v in face_set|set(edge))
            record=grouped[stage].setdefault(fi,dict(face_index=fi,face_vertices=list(face),edges=[]))
            record['edges'].append(list(edge))
    return [[groups[fi]for fi in sorted(groups)]for groups in grouped]


def _sub(a,b):return tuple(x-y for x,y in zip(a,b))
def _dot(a,b):return sum(x*y for x,y in zip(a,b))
def _cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def _sign(value):return 1 if value>0 else -1 if value<0 else 0


def check(points,records,deadline=float('inf')):
    """Return one strict whole-branch exclusion, otherwise retain it.

    An endpoint on/uncertain about the plane, or any side determinant containing
    zero, never excludes. Timeout propagates; the caller retains the whole cell.
    True configurations have the original planar convex regular face, even if
    its coordinate enclosure contains many nonplanar point combinations.
    """
    for record in records:
        if monotonic()>=deadline:raise TimeoutError('Original crossing allowance')
        face=record['face_vertices']
        if len(face)<3 or not set(face)<=set(points):raise ValueError('Prepared crossing face support missing')
        origin=points[face[0]];normal=_cross(_sub(points[face[1]],origin),_sub(points[face[2]],origin));planes={}
        def plane(v):
            if v not in planes:
                value=_dot(normal,_sub(points[v],origin));planes[v]=(_sign(value),value)
            return planes[v]
        for u,v in record['edges']:
            if monotonic()>=deadline:raise TimeoutError('Original crossing allowance')
            if u==v or u in face or v in face or u not in points or v not in points:
                raise ValueError('Prepared crossing edge is not disjoint/known')
            su,pu=plane(u);sv,pv=plane(v)
            if su*sv!=-1:continue
            direction=_sub(points[v],points[u]);signs=[];values=[]
            for a,b in zip(face,face[1:]+face[:1]):
                value=_dot(direction,_cross(_sub(points[a],points[u]),_sub(points[b],points[u])))
                sign=_sign(value)
                if not sign or signs and sign!=signs[0]:break
                signs.append(sign);values.append(str(value))
            if len(signs)==len(face):
                return dict(schema=SCHEMA,reason='strict original edge pierces face interior',
                            face=record['face_index'],edge=[u,v],endpoint_plane_signs=[su,sv],
                            side_determinant_signs=signs,endpoint_plane_values=[str(pu),str(pv)],side_determinant_values=values)
    return None
