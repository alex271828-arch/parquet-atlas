"""Construct strict links for the lower bound by exact spherical completion."""
import assemble  # set up project search paths
from parquet_c10_antiprism import symmetric_fold
from parquet_gj_angle_checks import fold_cosine as hinge
from parquet_layer_links import fold_id,fold_cosine,known_rays,extra_rays,convex,dot
from parquet_octagon_rim import link_fold
from functools import cache
@cache
def complete(w,x):
    rays=known_rays(w[:len(w)-2],x)
    y=extra_rays(rays,dot(rays[0],rays[-1]),w[-2],w[-1])
    assert y is not None
    rays.append(y)
    assert len(w)==len(rays) and convex(rays)
    return tuple(link_fold(rays,w,(i+1)%len(w))for i in range(len(w)))
def solve(t):
    angle={}
    def put(d,v):
        assert d not in angle or fold_cosine(angle[d])==fold_cosine(v)
        angle[d]=angle[t.twin[d]]=v
    for a in t.stars:
        if a[0] in t.optional:
            for d in a:put(d,fold_id(hinge(6,5,6)))
        if sorted(t.label[d]for d in a)==[3,3,3,10]:
            q=next(d for d in a if t.label[d]==10);put(q,fold_id(symmetric_fold()))
    # For a crown attached to a symmetric three-triangle belt,
    # the dihedral at the seam is the sum of the two cap angles.
    if all(len(a)==5 or sorted(t.label[d]for d in a) in ([4,6,10],[5,6,6],[3,3,5,5])for a in t.stars):
        for d,e in enumerate(t.twin):
            if (t.label[d]==4 and len(t.faces[t.fid[e]])==3
                and len(next(a for a in t.stars if d in a))==5):
                u,v=hinge(10,4,3),symmetric_fold()
                put(d,fold_id(u*v-((1-u*u)*(1-v*v)).sqrt()))
    pending=t.stars
    while pending:
        old=pending;pending=[]
        for a in old:
            for i in range(len(a)):
                r=a[i:]+a[:i]
                q=r[:len(a)-3]
                if all(d in angle for d in q):
                    values=complete(tuple(t.label[d]for d in r),tuple(angle[d]for d in q))
                    for d,v in zip(r,values):put(d,v)
                    break
            else:pending.append(a)
        if len(pending)==len(old):break
    return angle,pending
