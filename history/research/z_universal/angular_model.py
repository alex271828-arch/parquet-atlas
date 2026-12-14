"""A symmetric numerical seed for exact spherical fan recognition."""
from math import cos,sin,pi
import numpy as np
from scipy.optimize import least_squares
from openings import dart_actions
from certify_small import fans_of,links


def model(t):
    fans,n=fans_of(t)
    group=list(dart_actions(t))
    # An automorphism on corners acts on the underlying undirected
    # edges by the unordered pair of its endpoints.
    index={tuple(sorted((t.vid[d],t.vid[e]))):i for i,(d,e) in
           enumerate((d,e) for d,e in enumerate(t.twin) if d<e)}
    which=[]
    for v,w in index:
        which.append(min(index[tuple(sorted((t.vid[g[v]],t.vid[g[w]])))] for g in group))
    reps=sorted(set(which))
    ids=[reps.index(x) for x in which]
    tests={(w,tuple(ids[e] for e in q)) for w,q in fans}
    def rot(k):
        x=pi-2*pi/int(k)
        return np.array([[cos(x),-sin(x),0.],[sin(x),cos(x),0.],[0.,0.,1.]])
    blocks=[[(rot(a),q[i]) for i,a in enumerate(w)] for w,q in sorted(tests)]
    def residual(x):
        mats=[np.array([[1.,0.,0.],[0.,cos(y),-sin(y)],[0.,sin(y),cos(y)]]) for y in x]
        res=[]
        for seq in blocks:
            m=np.eye(3)
            for r,j in seq:m=m@mats[j]@r
            res.extend((m-np.eye(3)).ravel())
        return np.array(res)
    ans=least_squares(residual,[0.7]*len(reps),bounds=(0,pi),max_nfev=200,
                      ftol=1e-13,gtol=1e-13,xtol=1e-13)
    if np.max(np.abs(ans.fun))>1e-8:return None
    seed=[cos(ans.x[j]) for j in ids]
    cert=links.suggest(fans,seed)
    return cert,links.verify(fans,n,cert)
