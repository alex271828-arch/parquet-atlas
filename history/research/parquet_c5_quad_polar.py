"""Proper crossings of known edges in the spherical normal fan obstruct any convex closure."""
from collections import defaultdict
from functools import cache
from itertools import combinations
from parquet_c5_quad_deep import *
from parquet_rim10_search_links import vector
from parquet_layer_links import dot,cross

@cache
def vector_ball(k):return tuple(map(ball,vector(k)))
@cache
def pair(a,b):return cross(vector_ball(a),vector_ball(b))
@cache
def det(a,b,c):return dot(pair(a,b),vector_ball(c))
@cache
def inside(a,b,c,n):
    x=det(a,b,c)
    p,q,r=det(a,b,n),det(b,c,n),det(c,a,n)
    return x>0 and all(t>0 for t in (p,q,r)) or x<0 and all(t<0 for t in (p,q,r))
@cache
def intersect(a,b,c,d):
    if len({a,b,c,d})!=4:return False
    ac,ad,ca,cb=det(a,b,c),det(a,b,d),det(c,d,a),det(c,d,b)
    # In the common-normal frame x=(a x b) x (c x d),
    # x lies in positive cone(a,b) iff det(c,d,a)>0>det(c,d,b);
    # x lies in positive cone(c,d) iff det(a,b,d)>0>det(a,b,c).
    return ca>0 and cb<0 and ad>0 and ac<0 or ca<0 and cb>0 and ad<0 and ac>0

def polar(s):
    arcs=[]
    for (a,b),(face,_) in s.halfedges.items():
        if a<b and (b,a) in s.halfedges:
            second,_=s.halfedges[b,a];arcs.append(tuple(sorted((s.facets[face].normal,s.facets[second].normal))))
    if len(set(arcs))!=len(arcs):return False
    if any(intersect(*e,*g) for e,g in combinations(arcs,2)):return False
    incident=defaultdict(set)
    for f in s.facets:
        for v in f.ring:incident[v].add(f.normal)
    for local in incident.values():
        for tri in combinations(sorted(local),3):
            if any(inside(*tri,n) for n in s.by_normal if n not in tri):return False
    return True
if __name__=='__main__':
    import sys
    import parquet_c5_quad_growth as g
    from parquet_c5_quad_zcheck import witness
    def walk(s,v,words):
        if not polar(s) or witness(s)[0]:return next(iter(s.starts)),()
        return robust(s,v,words)
    g.pivot=walk
    n=932;j=2
    e,b=(tuple(map(tuple,v)) for v in load(BASE)['rows'][n-1]['layers'][j-1])
    fs=encode(first_disk(dict(edge_words=e,corner_words=b),frames(n),SEED));print('polar root',polar(IntervalSurface(fs)),flush=True)
    if len(sys.argv)>1:print(search((n,j,load(BASE)['rows'][n-1]['layers'][j-1],int(sys.argv[1]),4000)))
