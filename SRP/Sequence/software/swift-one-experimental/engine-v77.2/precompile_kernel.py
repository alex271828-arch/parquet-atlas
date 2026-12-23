"""Necessary closed-kernel test on outward coordinate boxes.

A numerical LP only proposes nonnegative rational face weights. Arb checks
that their weighted half-space residual is strictly positive throughout the
vertex bounding box. A kernel point belongs to the body, hence to that box.
Both consistent surface orientations must be excluded. No strict-kernel or
minimum-separation hypothesis is used; failed proposals leave the cell live.
"""
from fractions import Fraction
from time import monotonic
from flint import arb, fmpq
import numpy as np
from scipy.optimize import linprog


def orient(faces):
    edges={}
    for i,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]):
            edges.setdefault(tuple(sorted((a,b))),[]).append((i,1 if a<b else -1))
    if any(len(row)!=2 for row in edges.values()):return None
    signs={0:1};queue=[0]
    while queue:
        i=queue.pop()
        for a,b in zip(faces[i],faces[i][1:]+faces[i][:1]):
            row=edges[tuple(sorted((a,b)))];other=next((r for r in row if r[0]!=i),None)
            if other is None:return None
            j,s=other;value=-signs[i]*(1 if a<b else -1)*s
            if j in signs:
                if signs[j]!=value:return None
            else:signs[j]=value;queue.append(j)
    if len(signs)!=len(faces):return None
    return [f if signs[i]==1 else list(reversed(f)) for i,f in enumerate(faces)]


def check(points,faces,deadline):
    if faces is None or set(points)!=set(v for f in faces for v in f):return None
    # Cost gate only. Broad reconstruction boxes retain the unchanged search.
    if any(x.rad()>arb(1)/128 for q in points.values() for x in q):return None
    if monotonic()>=deadline:raise TimeoutError('kernel proposal allowance')
    def sub(a,b):return tuple(x-y for x,y in zip(a,b))
    def dot(a,b):return sum((x*y for x,y in zip(a,b)),arb(0))
    def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
    box=[]
    for j in range(3):
        q=next(iter(points.values()))[j]
        for p in points.values():q=q.union(p[j])
        box.append(q)
    normals=[];offsets=[]
    for f in faces:
        a,b,c=(points[v] for v in f[:3]);n=cross(sub(b,a),sub(c,a))
        normals.append(n);offsets.append(dot(n,a))
    matrix=np.asarray([[float(x.mid()) for x in n] for n in normals]);rhs=np.asarray([float(x.mid()) for x in offsets])
    norms=np.max(np.abs(matrix),axis=1)
    if not np.isfinite(matrix).all() or not np.isfinite(rhs).all() or np.any(norms==0):return None
    certificates=[]
    for sign in (1,-1):
        if monotonic()>=deadline:raise TimeoutError('kernel proposal allowance')
        proposal=linprog(sign*rhs/norms,A_eq=np.vstack((sign*matrix.T/norms,np.ones(len(faces)))),
            b_eq=[0,0,0,1],bounds=(0,None),method='highs',options={'time_limit':max(.001,deadline-monotonic())})
        if not proposal.success or proposal.fun>=0:return None
        weights=[Fraction.from_float(max(0.,float(x/y))) for x,y in zip(proposal.x,norms)]
        weighted=[arb(0)]*3;offset=arb(0)
        for w,n,b in zip(weights,normals,offsets):
            if not w:continue
            q=arb(fmpq(w.numerator,w.denominator))*sign
            weighted=[x+q*y for x,y in zip(weighted,n)];offset+=q*b
        margin=dot(weighted,box)-offset
        if not margin>0:return None
        certificates.append(dict(sign=sign,weights=[str(w) for w in weights],margin=str(margin)))
    return dict(reason='both closed-kernel orientations infeasible on vertex box',certificates=certificates)
