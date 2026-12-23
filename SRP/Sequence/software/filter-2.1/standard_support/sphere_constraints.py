"""Necessary local distance and vertex-injectivity conditions.

Exact equality is recognized only from identical regular-polygon chord
expressions, never from overlap of floating-point/interval coordinates.
Strict interval signs establish noncollinearity, noncoplanarity and sides.
All these conditions apply equally to open and closed embedded fragments.
"""
from .propagation_filter import vsub, norm, dot, divide, add, sub, mul, square, scale, S, key
from itertools import combinations
from . import propagation_filter as p

def equal_sphere_pairs(faces):
    constraints={}
    for f in faces:
        n=len(f)
        for i,j in combinations(range(n),2):
            k=min(j-i,n-(j-i))
            token=('unit',) if k==1 else ('chord',n,k)
            constraints.setdefault(p.key(f[i],f[j]),set()).add(token)
    vertices=sorted({v for f in faces for v in f})
    result=[]
    for v,w in combinations(vertices,2):
        shared=[]
        for a in vertices:
            if a in (v,w):continue
            va=constraints.get(p.key(v,a),set())
            wa=constraints.get(p.key(w,a),set())
            if va&wa:shared.append(a)
        if len(shared)>=3:result.append((v,w,shared))
    return result

def impossible_collision(P,pairs):
    for v,w,shared in pairs:
        anchors=[a for a in shared if a in P]
        if len(anchors)<3:continue
        for a,b,c in combinations(anchors,3):
            normal=p.cross(p.vsub(P[b],P[a]),p.vsub(P[c],P[a]))
            if p.norm(normal)[0]<=0:continue
            # Four noncoplanar sphere centers determine a point uniquely.
            for d in anchors:
                if d in (a,b,c):continue
                volume=p.dot(normal,p.vsub(P[d],P[a]))
                if volume[0]>0 or volume[1]<0:return True
            # Three noncollinear centers determine at most one point on each
            # strict side of their plane. Equal distances + equal sides force
            # v and w to coincide, forbidden for distinct polyhedron vertices.
            if v in P and w in P:
                sv=p.dot(normal,p.vsub(P[v],P[a]))
                sw=p.dot(normal,p.vsub(P[w],P[a]))
                if (sv[0]>0 and sw[0]>0) or (sv[1]<0 and sw[1]<0):return True
    return False


def sphere_gram_contradiction(P,D,adj,n):
    # A sought point W with distances to known anchors must give a PSD Gram
    # matrix of (b-a,c-a,W-a). No rank test or division by a small minor needed.
    for v in range(n):
        if v in P:continue
        anchors=sorted(adj[v]&P.keys())
        if len(anchors)<2:continue
        for a,b in combinations(anchors,2):
            U=vsub(P[b],P[a]); uu=norm(U)
            da,db=D[key(v,a)],D[key(v,b)]
            x=divide(sub(add(da,uu),db),(2*S,2*S))
            if sub(mul(da,uu),square(x))[1]<0:return True
        for a,b,c in combinations(anchors,3):
            U=vsub(P[b],P[a]); V=vsub(P[c],P[a])
            uu,vv,uv=norm(U),norm(V),dot(U,V)
            da,db,dc=D[key(v,a)],D[key(v,b)],D[key(v,c)]
            x=divide(sub(add(da,uu),db),(2*S,2*S))
            y=divide(sub(add(da,vv),dc),(2*S,2*S))
            det=sub(add(mul(mul(uu,vv),da),scale(mul(mul(uv,x),y),2)),
                    add(add(mul(uu,square(y)),mul(vv,square(x))),mul(da,square(uv))))
            if det[1]<0:return True
    return False

