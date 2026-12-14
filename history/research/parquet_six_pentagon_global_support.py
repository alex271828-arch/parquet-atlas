"""Iterate certified integer supports and rooted collars at fixed inventory."""
import argparse
from functools import cache
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack, eye

from parquet_six_pentagon_global_inventories import (
    Balance, ROOT, collar_domain, dependencies, ledger_matrix, regime)
from parquet_six_pentagon_high_balance import canonical


class Support:
    def __init__(self,n,rows,allowed):
        self.n,self.rows=n,rows
        kept,_,_,_=collar_domain(n,rows,allowed)
        self.ledger=Balance(n,rows,kept)
        self.M,self.b,self.cap,self.P=ledger_matrix(n,self.ledger)
        t=np.array([int((kind,k)==('F','T')) for kind,k in self.ledger.columns])
        self.M=np.vstack([self.M,t,self.P])
        self.Mexact=self.M.astype(object)
        self.sp=csr_matrix(self.M)

    def bound(self,c,dual,b,caps):
        scale=1000000
        y=np.rint(scale*dual).astype('int64').astype(object)
        excess=scale*c-y@self.Mexact
        return (int(y@b)+sum(int(u)*max(0,int(a)) for u,a in zip(caps,excess)))//scale

    def impossible(self,b,caps):
        # Slacks make this LP always feasible. Its dual yields a separation
        # of b from the feasible zonotope, verified by exact dot products.
        nr,nc=self.M.shape
        aug=hstack([self.sp,eye(nr),-eye(nr)],format='csr')
        limits=[(0,int(u))for u in caps]+[(0,None)]*(2*nr)
        lp=linprog([0]*nc+[1]*(2*nr),A_eq=aug,b_eq=b,bounds=limits)
        return lp.success and self.bound(np.zeros(nc,dtype='int64'),-lp.eqlin.marginals,b,caps)<0

    def linear_support(self,b,caps):
        candidates=caps>0
        bounds=np.column_stack([np.zeros_like(caps),caps])
        while np.any(candidates):
            cost=candidates.astype('int64')
            lp=linprog(-cost,A_eq=self.sp,b_eq=b,bounds=bounds)
            if not lp.success:
                if self.impossible(b,caps):return 'infeasible'
                return 'undecided'
            maximum=self.bound(cost,-lp.eqlin.marginals,b,caps)
            if maximum==0:
                caps[candidates]=0
                break
            live=(lp.x>1.e-8)&candidates
            if not np.any(live):break
            candidates[live]=False
        return 'feasible-relaxation'

    def tighten(self,inventory):
        b=np.concatenate((self.b,inventory)).astype('int64')
        caps=self.cap.copy()
        iterations=[]
        while True:
            previous=caps.copy()
            status=self.linear_support(b,caps)
            if status=='infeasible':
                return {'status':status,'iterations':iterations}
            supports={(kind,k)for (kind,k),bound in zip(self.ledger.columns,caps)if bound}
            stars=[t for t in self.ledger.stars if ('v',t)in supports]
            rings={k:r for k,r in self.ledger.rings.items() if ('p',k)in supports}
            layers={k:r for k,r in self.ledger.layers.items() if ('z',k)in supports and all(s in stars for s in r)}
            kept,_,stations,pairs=collar_domain(self.n,self.rows,layers,(stars,rings,layers))
            live_stars={canonical(stations[u])for edge in pairs for u in edge}
            iterations.append((len(live_stars),len(rings),len(kept)))
            if not kept or not rings:
                return {'status':'infeasible','iterations':iterations}
            for i,(kind,k) in enumerate(self.ledger.columns):
                if (kind=='z' and k not in kept) or (kind=='v' and k not in live_stars):
                    caps[i]=0
            if np.array_equal(caps,previous):break
        return dict(status='open',iterations=iterations,root_words=sorted(kept),pentagon_belts=sorted(rings),
                    stars=sorted(live_stars))


def run(path,minimum,limit,out):
    orig=json.loads(path.read_text())
    n=orig['n']
    rows=json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
    raw=dependencies()[0]
    models={}
    result=[]
    todo=sorted((f for f in orig['TRAZ']if f[3]>=minimum),key=lambda f:(-f[3],f))
    if limit:todo=todo[:limit]
    for idx,inventory in enumerate(todo):
        start=time.perf_counter()
        checks={}
        for kind in (('all',)if inventory[3]>2 else ('disjoint','long--long')):
            if inventory not in orig['modes'][kind]['TRAZ']:continue
            if kind not in models:
                allowed=raw if kind=='all' else {r for r in raw if regime(r[1])==kind}
                models[kind]=Support(n,rows,allowed)
            checks[kind]=models[kind].tighten(inventory)
        result.append(dict(TRAZ=inventory,domains=checks))
        print(idx+1,len(todo),inventory,[(w,r['status'],r['iterations'][-1:])for w,r in checks.items()],
              round(time.perf_counter()-start,2),flush=True)
        if out:
            tmp=out.with_suffix('.part')
            tmp.write_text(json.dumps(result,separators=(',',':'))+'\n')
            tmp.replace(out)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('outer',type=Path)
    ap.add_argument('--minimum-z',type=int,default=2)
    ap.add_argument('--limit',type=int)
    ap.add_argument('--output',type=Path)
    opt=ap.parse_args()
    run(opt.outer,opt.minimum_z,opt.limit,opt.output)
