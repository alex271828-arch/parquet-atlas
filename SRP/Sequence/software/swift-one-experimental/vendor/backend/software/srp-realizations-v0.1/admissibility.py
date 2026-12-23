"""Exact strict-kernel and radial-degree-one verification of a closed sphere."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import linprog
from itertools import combinations
from fractions import Fraction
from collections import defaultdict,Counter
from algebraic import A,add,sub,scale,dot,cross,det,solve


def sphere_topology(faces):
    vertices={v for f in faces for v in f};edges=defaultdict(list);links=defaultdict(list)
    for f in faces:
        if len(f)<3 or len(set(f))!=len(f):return False
        for i,v in enumerate(f):
            u=f[(i+1)%len(f)];edges[tuple(sorted((v,u)))].append((v,u))
            links[v].append((f[i-1],u))
    if len(vertices)-len(edges)+len(faces)!=2:return False
    if any(len(es)!=2 or es[0]!=es[1][::-1] for es in edges.values()):return False
    adj=defaultdict(set)
    for a,b in edges:adj[a].add(b);adj[b].add(a)
    seen=set();stack=[min(vertices)]
    while stack:
        v=stack.pop()
        if v in seen:continue
        seen.add(v);stack.extend(adj[v]-seen)
    if seen!=vertices:return False
    for v,es in links.items():
        nxt=dict(es)
        if len(nxt)!=len(es) or set(nxt)!=set(nxt.values()):return False
        start=next(iter(nxt));u=start;seen=set()
        while u not in seen:seen.add(u);u=nxt[u]
        if u!=start or len(seen)!=len(es):return False
    return True


def kernel_orientation(normals,offsets,n,sign):
    N=[scale(row,sign) for row in normals];b=[x*sign for x in offsets]
    matrix=[list(row)+[A(1)] for row in N];rhs=list(b)
    for i in range(3):
        for s in (-1,1):
            row=[A(0)]*4;row[i]=A(s);matrix.append(row);rhs.append(A(n))
    numeric=np.array([[float(x) for x in row] for row in matrix]);right=np.array([float(x) for x in rhs])
    fitted=linprog([0,0,0,-1],A_ub=numeric,b_ub=right,bounds=[(None,None)]*4,method='highs')
    if not fitted.success:return dict(state='unresolved',reason='LP proposal failed')
    c=tuple(A(Fraction(float(x)).limit_denominator(10**9)) for x in fitted.x[:3])
    if all((z-dot(row,c)).sign()>0 for row,z in zip(N,b)):
        return dict(state='positive',center=c,orientation=sign)
    residual=right-numeric@fitted.x
    active=[int(i) for i in np.argsort(abs(residual)) if abs(residual[i])<1e-6]
    if len(active)<4:active=list(map(int,np.argsort(abs(residual))[:8]))
    # Every successful certificate is exact, regardless of proposed active set.
    for trial,indices in enumerate(combinations(active,4)):
        if trial>=5000:break
        block=[matrix[i] for i in indices]
        try:
            dual=solve([list(col) for col in zip(*block)],[A(0),A(0),A(0),A(1)])
        except ZeroDivisionError:continue
        if any(x.sign()<0 for x in dual):continue
        upper=sum((x*rhs[i] for x,i in zip(dual,indices)),A())
        if upper.sign()<=0:
            return dict(state='nonpositive',orientation=sign,dual_indices=list(indices),dual=[x.text() for x in dual],margin_upper=upper.text())
        try:point=solve(block,[rhs[i] for i in indices])
        except ZeroDivisionError:continue
        c=tuple(point[:3])
        if all((z-dot(row,c)).sign()>0 for row,z in zip(N,b)):
            return dict(state='positive',center=c,orientation=sign)
    return dict(state='unresolved',reason='no exact LP certificate')


def check(faces,points):
    assert sphere_topology(faces)
    n=len(points);normals=[];offsets=[]
    for f in faces:
        a,b,c=[points[v] for v in f[:3]];normal=cross(sub(b,a),sub(c,a));normals.append(normal);offsets.append(dot(normal,a))
    attempts=[]
    for sign in (1,-1):
        result=kernel_orientation(normals,offsets,n,sign);attempts.append(result)
        if result['state']=='positive':break
    positive=next((r for r in attempts if r['state']=='positive'),None)
    if positive is None:
        if len(attempts)==2 and all(r['state']=='nonpositive' for r in attempts):
            return dict(admissible=False,complete=True,reason='no_strict_kernel',kernel_certificates=attempts)
        return dict(admissible=False,complete=False,reason='kernel_unresolved')
    center=positive['center'];sign=positive['orientation'];P=[sub(p,center) for p in points]
    triangles=[(f[0],f[i],f[i+1]) for f in faces for i in range(1,len(f)-1)]
    if sign<0:triangles=[(a,c,b) for a,b,c in triangles]
    assert all(det(P[a],P[b],P[c]).sign()>0 for a,b,c in triangles)
    edges={tuple(sorted((a,b))) for tri in triangles for a,b in zip(tri,tri[1:]+tri[:1])}
    ray=None
    for k in range(1,2*len(edges)+2):
        proposed=(A(1),A(k),A(k*k))
        if all(det(P[a],P[b],proposed) for a,b in edges):ray=proposed;break
    assert ray is not None
    hits=[]
    for i,(a,b,c) in enumerate(triangles):
        if det(ray,P[b],P[c]).sign()>0 and det(P[a],ray,P[c]).sign()>0 and det(P[a],P[b],ray).sign()>0:hits.append(i)
    witness=dict(center=[x.text() for x in center],orientation=sign,ray=[x.text() for x in ray],radial_degree=len(hits),hit_triangles=hits)
    return dict(admissible=len(hits)==1,complete=True,reason='radial_degree_one' if len(hits)==1 else 'overlapping_radial_cover',**witness)
