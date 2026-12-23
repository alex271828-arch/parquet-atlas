"""Rigorous trihedral seed coordinates and exhaustive distance propagation.

Three faces whose corners form the three pairs of three unit rays fix their
Gram matrix. Its Cholesky construction fixes the rays up to an isometry; the
last sign is a global reflection. Each face's affine recurrence then fixes
all of that face. All bounds are outward integer intervals. No convex fold,
orientation, star-centre or closed-surface assumption is used here.

Certificates bind the full labelled input and a seed vertex only. Replay
reconstructs the seed independently of any coordinates supplied by discovery
and reruns propagation without time, node or branch limits.
"""
from functools import lru_cache
from . import propagation_filter as p




def fans(faces):
    incident={}
    for i,f in enumerate(faces):
        for j,v in enumerate(f):incident.setdefault(v,[]).append((i,f[j-1],f[(j+1)%len(f)]))
    result={}
    for v,corners in incident.items():
        if len(corners)!=3:continue
        rays=sorted({u for _,a,b in corners for u in (a,b)})
        pairs={tuple(sorted((a,b))) for _,a,b in corners}
        if len(rays)==3 and len(pairs)==3 and all(a!=b for _,a,b in corners):
            result[v]=(rays,corners)
    return result


def _construct(faces,vertex):
    fan=fans(faces).get(vertex)
    if fan is None:return dict(status='unavailable')
    rays,corners=fan
    dots={tuple(sorted((a,b))):p.neg(p.cosine(len(faces[i]),1)) for i,a,b in corners}
    a,b,c=rays
    ab,ac,bc=(dots[tuple(sorted(pair))] for pair in ((a,b),(a,c),(b,c)))
    by2=p.sub(p.ONE,p.square(ab))
    if by2[1]<0:return dict(status='impossible',reason='negative_second_Gram_pivot')
    by=p.root((max(0,by2[0]),by2[1]))
    if by[0]<=0:return dict(status='unavailable',reason='uncertain_seed_denominator')
    cy=p.divide(p.sub(bc,p.mul(ab,ac)),by)
    cz2=p.sub(p.sub(p.ONE,p.square(ac)),p.square(cy))
    if cz2[1]<0:return dict(status='impossible',reason='negative_third_Gram_pivot')
    cz=p.root((max(0,cz2[0]),cz2[1]))
    points={vertex:(p.ZERO,p.ZERO,p.ZERO),a:(p.ONE,p.ZERO,p.ZERO),
            b:(ab,by,p.ZERO),c:(ac,cy,cz)}
    for fi,_,_ in corners:
        f=faces[fi];j=f.index(vertex)
        walk=[f[(j-1+k)%len(f)] for k in range(len(f))]
        coefficient=p.add(p.ONE,p.scale(p.cosine(len(f),1),2))
        for k in range(3,len(walk)):
            u=walk[k]
            if u not in points:
                points[u]=p.vadd(points[walk[k-3]],p.vmul(p.vsub(points[walk[k-1]],points[walk[k-2]]),coefficient))
    return dict(status='ready',positions=points,seed_faces=[i for i,_,_ in corners],
                third_pivot=cz2,seed_vertices=len(points))


@lru_cache(maxsize=4096)
def _cached_seed(seed_faces,vertex):
    # Cache eviction affects speed only; every frame is reconstructed from its
    # three exact face words, never inherited from an arbitrary placement.
    return _construct([list(f) for f in seed_faces],vertex)


def construct(faces,vertex,*,fresh=False):
    fan=fans(faces).get(vertex)
    if fan is None:return dict(status='unavailable')
    seed_faces=tuple(tuple(faces[i]) for i,_,_ in fan[1])
    raw=_construct([list(f) for f in seed_faces],vertex) if fresh else _cached_seed(seed_faces,vertex)
    result=dict(raw)
    if 'positions' in result:result['positions']=dict(result['positions'])
    if 'seed_faces' in result:result['seed_faces']=[i for i,_,_ in fan[1]]
    return result

