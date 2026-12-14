"""Simultaneous integer incidence projection for the unregistered five-face PPs.

The ledger is conditional on the previous P and Z frontier classifications.
The separately saved exceptions and trapezoid-free types bypass this ledger.
For every other new body, each pentagon has a degree-five corner and each
trapezoid belongs to the residual 147-word list. All p in 0..12 are admitted
as a single integer variable. Feasibility gives a formal incidence witness;
infeasibility excludes an entire slice.
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import json
import time
import z3

from parquet_host_frontier import dependencies
from parquet_six_pentagon_global_incidence import add_terms
from parquet_six_pentagon_high_balance import Balance, ROOT, P, LABEL, ZID
from parquet_small_z_4455_batch_balance import column
from parquet_six_pentagon_collar_profiles import Inventory
from parquet_small_z_shared_stars import ID


def mark_key(a,b):
    return min((a,b),(b[::-1],a[::-1]))


def pentagon_pairs(ring):
    """Count signed directed shared-P sides using the two full endpoint fans."""
    signed = Counter()
    shared = 0
    for j,u in enumerate(ring):
        v=ring[(j+1)%5]
        assert (u[-1]==5)==(v[0]==5)
        if u[-1]!=5:continue
        shared+=1
        here=mark_key(u,v)
        there=mark_key(v[1:]+(5,), (5,)+u[:-1])
        if here!=there:
            signed[min(here,there),max(here,there)]+=1 if here<there else -1
    return signed,sum(f.count(5) for f in ring)-shared


class AllOrders:
    def __init__(self):
        rows=json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
        rows={k:r for k,r in rows.items() if k!='Q932'}
        # The previous six-P builder uses 42-n as a cheap upper bound on
        # local loss. Passing 42 permits every possible local vertex or P/Z
        # row over this angle alphabet; we replace both global right sides.
        words,_,_=dependencies()
        self.b=b=Balance(0,rows,words)
        assert len(b.rings)==243 and len(b.layers)==147
        pair_info=Inventory(True,rows,words)
        ids={k:i for i,k in enumerate(pair_info.words)}
        self.s=z3.SolverFor('QF_LIA')
        self.p,self.n,self.z=z3.Ints('p n z')
        self.x=[z3.Int(f'c{i}') for i,_ in enumerate(b.columns)]
        self.s.add(self.p>=0,self.p<=12,self.n>=4,self.n<=24+3*self.p,self.z>=2)
        rhs={'N':self.n,'lost':24+3*self.p-self.n,'pentagons':self.p}
        for name,row in b.system.items():
            self.s.add(add_terms([amt*self.x[j] for j,amt in row.items()])==rhs.get(name,0))
        self.s.add(self.z==add_terms([self.x[j] for j in b.zcols]))
        faces={k:self.x[j] for j,(kind,k) in enumerate(b.columns) if kind=='F'}
        faces.update(Z=self.z,P=self.p)
        self.faces=faces
        extra=defaultdict(list)
        d5=[]
        for j,(kind,key) in enumerate(b.columns):
            x=self.x[j];self.s.add(x>=0)
            if kind=='p':
                self.s.add(x<=self.p)
                directed,neighbors=pentagon_pairs(b.rings[key])
                for sig,amt in directed.items():
                    if amt:extra['pp',sig].append(amt*x)
                self.s.add(z3.Implies(x>0,self.p>neighbors))
            elif kind=='z':
                k=ids[key];seen=pair_info.inputs[k][2]
                for f,num in seen.items():
                    self.s.add(z3.Implies(x>0,faces[f]>=num))
                if not pair_info.pair_ok[k]:
                    self.s.add(z3.Implies(x>0,self.z!=2))
                if not pair_info.triple_ok[k]:
                    self.s.add(z3.Implies(x>0,self.z!=3))
                for sig,amt in column(*key)[0]:
                    if amt:extra['zz',sig].append(amt*x)
            elif kind=='v':
                self.s.add(x<=self.n)
                if len(key)==5:d5.append(x)
        self.s.add(add_terms(d5)>=self.p)
        for terms in extra.values():self.s.add(add_terms(terms)==0)

    def check(self,ms,conditions):
        self.s.set(timeout=ms)
        start=time.monotonic()
        state=self.s.check(*conditions)
        result={'status':str(state),'seconds':round(time.monotonic()-start,4)}
        if state==z3.sat:
            model=self.s.model()
            result['n']=model.eval(self.n).as_long()
            result['faces']={kind:model.eval(v).as_long() for kind,v in self.faces.items()}
        if state==z3.unknown:result['reason']=self.s.reason_unknown()
        return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--p',type=int,nargs='*',default=range(13))
    parser.add_argument('--ms',type=int,default=3000)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    solver=AllOrders()
    results={}
    for p in args.p:
        rows={}
        rows['any']=solver.check(args.ms,[solver.p==p])
        if rows['any']['status']!='unsat':
            for name,target,lo,hi in [('z',solver.z,2,(72+4*p)//6),
                    ('n',solver.n,4,24+3*p)]:
                for direction in ('min','max'):
                    a,b=lo,hi
                    while a<b:
                        mid=(a+b+(direction=='max'))//2
                        answer=solver.check(args.ms,[solver.p==p,
                              target<=mid if direction=='min' else target>=mid])
                        if answer['status']=='unknown':break
                        if direction=='min':
                            if answer['status']=='sat':b=mid
                            else:a=mid+1
                        else:
                            if answer['status']=='sat':a=mid
                            else:b=mid-1
                    rows[f'{direction}_{name}']=[a,b]
        print(p,rows,flush=True)
        results[p]=rows
    if args.output:args.output.write_text(json.dumps(dict(relaxation='global incidence equations',rows=results),indent=2)+'\n')

if __name__=='__main__':main()
