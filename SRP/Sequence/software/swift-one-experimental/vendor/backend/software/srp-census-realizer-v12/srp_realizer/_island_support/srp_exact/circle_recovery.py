"""Selected v6 definitions; see ../PROVENANCE.json for the exact source."""
from itertools import combinations


def interval_geometry_pruner(faces):
    """Return a strict outward edge/face crossing predicate for known faces.

    A positive result is an exclusion witness only.  Failure to find one says
    nothing about embedding.  Input faces must already satisfy their exact
    regular metrics, as established by the recovery construction ledger.
    """
    from .geometry import sub,cross,dot,show
    faces=[tuple(face) for face in faces]
    def predicate(bounds):
        available=[i for i,face in enumerate(faces) if set(face)<=bounds.keys()]
        hulls={i:tuple(_coordinate_hull(bounds,faces[i],axis) for axis in range(3)) for i in available}
        for i,j in combinations(available,2):
            if any(hulls[i][axis]<hulls[j][axis] or hulls[j][axis]<hulls[i][axis] for axis in range(3)):
                continue
            for source,target in ((i,j),(j,i)):
                face,other=faces[source],faces[target]
                for k,u in enumerate(face):
                    v=face[(k+1)%len(face)];p,q=bounds[u],bounds[v]
                    for index in range(1,len(other)-1):
                        triangle=(other[0],other[index],other[index+1])
                        x,y,z=(bounds[w] for w in triangle)
                        normal=cross(sub(y,x),sub(z,x))
                        sp,sq=dot(sub(p,x),normal),dot(sub(q,x),normal)
                        if not ((sp>0 and sq<0) or (sp<0 and sq>0)):
                            continue
                        factor=sp/(sp-sq)
                        point=[a+factor*b for a,b in zip(p,sub(q,p))]
                        margins=[dot(cross(sub(b,point),sub(c,point)),normal)
                                 for b,c in ((y,z),(z,x),(x,y))]
                        if all(m>0 for m in margins):
                            return dict(status='excluded',strict_interval=True,
                                reason='A face edge strictly pierces another face interior',
                                face_indices_zero_based=[source,target],source_edge=[u,v],
                                target_triangle=list(triangle),endpoint_plane_signs=[show(sp),show(sq)],
                                triangle_strict_slacks=list(map(show,margins)),
                                plane_incidence='Exact segment-plane interpolation identity',
                                point_enclosures=list(map(show,point)))
        return None
    return predicate



def _coordinate_hull(bounds,labels,axis):
    result=bounds[labels[0]][axis]
    for label in labels[1:]:
        result=result.union(bounds[label][axis])
    return result

