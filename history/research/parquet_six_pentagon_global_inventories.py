"""Certified finite outer polytope of face inventories at a specified order.

Solve continuous linear programs in small integral objective directions and
turn their dual weights into integer certificates. For any vector y, matrix
of counted incidences M, equalities Mx=b, and coordinate bounds 0<=x<=u,

    c.x <= y.b + sum_j u_j max(0,c_j - (y.M)_j).

This remains an exact bound even if the numerical optimizer supplies a poor y.
The number of triangles follows from Euler once R,A,Z and n are fixed.
"""
import argparse
from collections import Counter
from itertools import product
import json
from math import gcd
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

from parquet_host_frontier import dependencies
from parquet_six_pentagon_high_balance import Balance, ROOT
from parquet_six_pentagon_high_collars import solve as collar_domain
from parquet_six_pentagon_high_two_z import regime


def matrix(n, rows, allowed):
    kept,_,_,_ = collar_domain(n,rows,allowed)
    ledger = Balance(n,rows,kept)
    return (*ledger_matrix(n,ledger),len(kept))


def ledger_matrix(n,ledger):
    columns = ledger.columns
    M = np.zeros((len(ledger.system),len(columns)), dtype='int64')
    b = np.zeros(len(M), dtype='int64')
    for i,(key,row) in enumerate(ledger.system.items()):
        b[i] = ledger.rhs.get(key,0)
        for j,a in row.items():
            M[i,j] = a
    caps = np.array([6 if k=='p' else (n if k=='v' else (15 if k=='z' else 2*n))
                     for k,_ in columns], dtype='int64')
    # Every Z root word counts a single trapezoid.
    projections = np.array([[int(k=='F' and f=='R'),int(k=='F' and f=='A'),int(k=='z')]
                            for k,f in columns], dtype='int64').T
    return M,b,caps,projections


def bounds(n, rows, allowed, seeds, radius, restrict_z=None):
    M,b,caps,P,words = matrix(n,rows,allowed)
    if restrict_z is not None:
        M=np.vstack([M,P[2]])
        b=np.append(b,restrict_z)
    # Use the sparse matrix for LPs and the dense integer matrix for the certificates.
    sparse = csr_matrix(M)
    active = set(seeds)
    cuts = []
    candidates = sorted([q for q in product(range(-radius,radius+1),repeat=3)
        if gcd(*q)==1],key=lambda q:sum(map(abs,q)))
    for q in candidates:
        c=np.array(q) @ P
        result=linprog(-c,A_eq=sparse,b_eq=b,bounds=np.column_stack((np.zeros_like(caps),caps)),
                       method='highs')
        if not result.success:
            raise ValueError(f'Could not optimize {q}: {result.message}')
        scale=1000000
        y=np.rint(-scale*result.eqlin.marginals).astype('int64')
        # Python ints make the certificate independent of machine word size.
        yy=y.astype(object)
        numerator=int(yy @ b) + sum(int(u)*max(0,int(x))
                                    for u,x in zip(caps,scale*c-yy @ M))
        bound=numerator//scale
        keep={t for t in active if sum(x*v for x,v in zip(q,t[1:]))<=bound}
        if keep!=active:
            cuts.append((q,bound))
            active=keep
    return active,dict(root_words=words,direction_radius=radius,active_cuts=cuts)


def run(n,radius):
    rows=json.loads((ROOT/'output/parquet-pass-5.json').read_text())['belts']
    allowed=dependencies()[0]
    inventories={(2*n-22-2*(r+a+z),r,a,z)
                 for r in range(n) for a in range(n) for z in range(2,16)
                 if 2*(r+a+z)<=2*n-22}
    domains={}
    for mode in ('all','disjoint','long--long'):
        words=allowed if mode=='all' else {key for key in allowed if regime(key[1])==mode}
        use=inventories if mode=='all' else [s for s in inventories if s[3]==2]
        remaining,cert=bounds(n,rows,words,use,radius,None if mode=='all' else 2)
        domains[mode]={'TRAZ':sorted(remaining),**cert}
        if mode=='all':inventories=remaining
    final={f for f in inventories if f[3]>2} | set(map(tuple,domains['disjoint']['TRAZ'])) | set(map(tuple,domains['long--long']['TRAZ']))
    return dict(n=n,initial_words=len(allowed),modes=domains,TRAZ=sorted(final),
                count_by_z=sorted(Counter(s[3] for s in final).items()))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n',type=int,default=42)
    parser.add_argument('--radius',type=int,default=3)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    report=run(args.n,args.radius)
    if args.output:
        args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(len(report['TRAZ']),report['count_by_z'])
