"""Propose interior witnesses numerically; outward determinant verification is separate."""
import argparse
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from scipy.spatial import ConvexHull,QhullError
from scipy.optimize import linprog
from flint import arb,ctx

def midpoint(v):
    if isinstance(v,(float,int,np.number)):return float(v)
    return float(arb(str(v)).mid())

def det(a,b,c):
    return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])

def proposals(points,per_target=4,ray_certificates=False):
    """Return lists of (target,a,b,c,d) with margins and general positive-ray dependencies."""
    labels=sorted(points);P=np.array([[midpoint(c) for c in points[v]] for v in labels])
    if len(labels)<5 or not np.all(np.isfinite(P)):return [],[]
    try:
        hull=ConvexHull(P)
    except QhullError:
        return [],[]
    corners=sorted(hull.vertices); other=sorted(set(range(len(P)))-set(corners))
    if not other:return [],[]
    ids=np.array(list(combinations(corners,4)))
    A,B,C,D=(P[ids[:,j]] for j in range(4))
    N=[np.cross(C-B,D-B), np.cross(D-A,C-A),np.cross(B-A,D-A),np.cross(C-A,B-A)]
    # Each normal points out or in according to the common tetrahedron orientation.
    orig=[B,A,A,A]
    opposite=[A,B,C,D]
    norm=np.array([np.linalg.norm(n,axis=1) for n in N])
    proj=np.array([np.einsum('ij,ij->i',n,v-o) for n,v,o in zip(N,opposite,orig)])
    good=np.logical_and(abs(proj[0])>1.e-13,np.min(norm,axis=0)>1.e-13)
    tets=[];rays=[]
    for v in other:
        distances=np.array([np.einsum('ij,ij->i',n,P[v]-o) for n,o in zip(N,orig)])
        signed=distances*np.sign(proj)/np.maximum(norm,1.e-25)
        margin=np.min(signed,axis=0);margin[~good]=-np.inf
        for k in np.argsort(margin)[-per_target:][::-1]:
            if margin[k]>1.e-11:
                tets.append(dict(vertices=[labels[v],*[labels[u]for u in ids[k]]],margin=float(margin[k])))
        if ray_certificates:
            row=ray_proposal(labels,P,v,corners)
            if row:rays.append(row)
    return tets,rays

def ray_proposal(labels,P,v,corners):
    rr=P[corners]-P[v]
    norm=np.linalg.norm(rr,axis=1)
    if min(norm)<=1.e-12:return None
    unit=rr/norm[:,None]; n=len(unit)
    Aeq=np.vstack((unit.T,np.ones(n)))
    result=linprog([0]*n+[-1],A_ub=np.c_[-np.eye(n),np.ones(n)],b_ub=np.zeros(n),
                   A_eq=np.c_[Aeq,np.zeros(4)],b_eq=[0,0,0,1],bounds=(0,None),method='highs')
    if not result.success or result.x[-1]<1.e-10:return None
    weight=result.x[:n]/norm
    triples=np.array(list(combinations(range(n),3)));jd=abs(np.linalg.det(unit[triples]))
    scores=jd*np.min(result.x[triples],axis=1)
    pivot=list(triples[np.argmax(scores)])
    if max(scores)<1.e-11:return None
    # Dyadic weights are exact and positive; the verifier will solve the three free weights.
    fixed=[]
    for j in set(range(n))-set(pivot):
        w=float(weight[j])
        if w<=0:continue
        numerator,den=w.as_integer_ratio()
        fixed.append([labels[corners[j]],numerator,-(den.bit_length()-1)])
    return dict(vertex=labels[v],pivot=[labels[corners[j]] for j in pivot],fixed=fixed,nominal_score=float(max(scores)))

def difference(a,b):return tuple(x-y for x,y in zip(a,b))

def verify_rays(points,r):
    p=points[r['vertex']]; a,b,c=[difference(points[j],p) for j in r['pivot']]
    v=[arb(0),arb(0),arb(0)]
    for j,num,exp in r['fixed']:
        if num<=0:raise ValueError('Expected positive fixed ray weights')
        w=arb(num)*arb(2)**exp
        for k,x in enumerate(difference(points[j],p)):v[k]-=w*x
    den=det(a,b,c)
    signs=[det(v,b,c),det(a,v,c),det(a,b,v)]
    return bool((den>0 and all(x>0 for x in signs)) or (den<0 and all(x<0 for x in signs)))

def verify_tet(points,ids):
    p,a,b,c,d=[points[i] for i in ids]; pp=difference(p,a);bb=difference(b,a);cc=difference(c,a);dd=difference(d,a)
    volume=det(bb,cc,dd);weights=[det(pp,cc,dd),det(bb,pp,dd),det(bb,cc,pp)]
    weights.append(volume-sum(weights))
    return bool((volume>0 and all(x>0 for x in weights)) or(volume<0 and all(x<0 for x in weights)))

def extract(raw):
    raw=raw.get('samples',raw) if isinstance(raw,dict) else raw
    if not isinstance(raw,list):raw=[raw]
    rows=[]
    for r in raw:
        points=r.get('points',r)
        if isinstance(points,list):points=dict(enumerate(points))
        else: points={int(k):v for k,v in points.items()}
        rows.append(points)
    return rows

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
    p.add_argument('--per-target',type=int,default=2);p.add_argument('--bank-limit',type=int,default=180);p.add_argument('--rays',action='store_true')
    a=p.parse_args();samples=extract(json.loads(a.input.read_text()));uses=defaultdict(dict);raybank=[]; hits=0
    with ctx.workprec(160):
        for i,s in enumerate(samples):
            ts,rs=proposals(s,a.per_target,a.rays)
            S={k:tuple(arb(v) if isinstance(v,(int,float)) else arb(str(v)) for v in row) for k,row in s.items()}
            for row in ts:
                ids=tuple(row['vertices'])
                if verify_tet(S,ids):uses[ids][i]=row['margin']
            for r in rs:
                if verify_rays(S,r):raybank.append(dict(sample=i,**r))
    # First cover distinct samples greedily, then add commonly verified backups.
    pending=set(range(len(samples))); rank=[];total=set()
    while uses and len(rank)<a.bank_limit:
        best=max(uses,key=lambda q:(len(uses[q].keys()&pending),len(uses[q]),max(uses[q].values())))
        total.update(uses[best]);pending-=uses[best].keys()
        rank.append(dict(vertices=best,proved_sample_count=len(uses[best]),best_margin=max(uses[best].values())))
        del uses[best]
    a.out.write_text(json.dumps(dict(scope='Each tuple is a proposal on other boxes: strict outward signs are required before exclusion.',samples=len(samples),covered_samples=len(total),tetrahedra=rank,ray_dependences=raybank),indent=2)+'\n')
if __name__=='__main__':main()
