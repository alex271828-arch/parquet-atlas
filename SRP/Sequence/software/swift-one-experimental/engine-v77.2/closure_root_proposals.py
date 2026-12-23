"""Bounded numerical proposals for an implicit closure; never coverage evidence.

Every proposed root requires the independent outward/exact acceptance path.
Failure to converge, a missed root, or an exhausted proposal budget leaves the
search domain untouched. The exhaustive interval cover discovers what remains.
"""
import time
import numpy as np
from scipy.optimize import least_squares
from flint import arb


class RootProposals:
    def __init__(self,model):
        self.model=model;n=model.n;m=len(model.rows)
        self.Q=np.zeros((m,n,n));self.L=np.zeros((m,n));self.c=np.zeros(m)
        for k,row in enumerate(model.rows):
            for ids,coefficient in row:
                value=float(coefficient.mid())
                if not ids:self.c[k]+=value
                elif len(ids)==1:self.L[k,ids[0]]+=value
                else:self.Q[k,ids[0],ids[1]]+=value
        self.Q=(self.Q+self.Q.transpose(0,2,1))/2
        fixed=model.block.backend.fixed
        points=model.points([arb(0)for _ in range(n)])
        centroid=[sum(float(points[v][i].mid())for v in fixed)/len(fixed)for i in range(3)]
        self.center=np.asarray([centroid[i]/float(model.scale.mid())if i==1 else centroid[i]for _,i in model.variables])

    def values(self,x):return np.einsum('i,kij,j->k',x,self.Q,x)+self.L@x+self.c
    def jacobian(self,x):return 2*np.einsum('kij,j->ki',self.Q,x)+self.L

    def propose(self,center,max_evaluations=150):
        try:
            answer=least_squares(self.values,np.asarray(center,dtype=float),jac=self.jacobian,
                max_nfev=max_evaluations,ftol=1e-11,xtol=1e-11,gtol=1e-11)
        except(ValueError,FloatingPointError,np.linalg.LinAlgError):return None
        if not np.isfinite(answer.x).all()or max(abs(self.values(answer.x)))>1e-8:return None
        return answer.x.tolist()

    def scout(self,seconds=2,starts=128,seed=0):
        rng=np.random.default_rng(seed);started=time.monotonic();roots=[];attempts=0
        for i in range(starts):
            if time.monotonic()-started>=seconds:break
            center=self.center+rng.normal(size=self.model.n)*(.5,1,2,4)[i%4]
            root=self.propose(center);attempts+=1
            if root is not None and not any(np.linalg.norm(np.asarray(root)-np.asarray(r))<1e-6 for r in roots):roots.append(root)
        return dict(proposals=roots,attempts=attempts,seconds=time.monotonic()-started,coverage_complete=False)
