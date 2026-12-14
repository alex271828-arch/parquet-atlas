"""Whole-rim certificates at every exposed circuit for the difficult start Q932.2."""
from collections import Counter
from parquet_c5_quad_growth import *
from parquet_c5_quad import ADJACENT
from parquet_c6_quad_rims import gap_possible
from parquet_layer_links import fold_cosine
from parquet_sixty_single_quad_lazy import angular_menu,candidate
from parquet_z_4444_continuous_cover import obligations,rim_pass

def rim_ok(s):
    nxt=dict(iter(s.starts))
    if len(nxt)!=len(s.starts) or len(set(nxt.values()))!=len(nxt):return True
    hs={x:ball(fold_cosine(x)) for f in s.starts.values() for x in f.folds}
    tests=obligations(hs,words=WORDS,allowed=LABELS,adjacent=ADJACENT,gap_possible=gap_possible)
    pending=set(nxt)
    while pending:
        v=min(pending);p=[]
        while v in pending:
            f=s.starts[v,nxt[v]];p.append((f.labels,f.folds));pending.remove(v);v=nxt[v]
        if len(p)>=3 and not rim_pass(p,tests,True):return False
    return True

def possible_lengths(fs):
    from parquet_rim10_realization import intrinsic_steps,dual_obstruction,ImpossibleLengths
    import numpy as np
    from scipy.optimize import linprog
    edges={}; rows=[]
    for f in fs:
        eq=({},{});r=f.ring
        for a,b,pair in zip(r,r[1:]+r[:1],intrinsic_steps(f.word)):
            j=edges.setdefault(tuple(sorted((a,b))),len(edges))
            for d,k in zip(eq,pair):
                if k!=0:d[j]=k
        rows.extend(eq)
    n=len(edges); mat=np.zeros((len(rows),n))
    for i,r in enumerate(rows):
        for j,k in r.items():mat[i,j]=float(ball(k))
    if linprog(np.zeros(n),A_eq=mat,b_eq=np.zeros(len(rows)),bounds=(1,None),method='highs').success:return True
    try:dual_obstruction(rows,mat)
    except ImpossibleLengths:return False
    return True

def robust(s,v,words):
    if not possible_lengths(s.facets):return next(iter(s.starts)),()
    if not rim_ok(s):return next(iter(s.starts)),()
    menu=[]
    for e,f in s.starts.items():
        m=angular_menu(f,s.ends[e])
        if m is None:continue
        m=[o for o in m if o[1] in words]
        menu.append((len(m),sum(len(repr(fold_cosine(a))) for a,w in m),e,m))
    if not menu:return None
    n,size,e,m=min(menu,key=lambda q:(q[0],q[1],q[2] if not v else q[2][::-1]))
    return e,[q for a,w in m if (q:=candidate(s,e,a,w)) is not None]
def run(v):
    import parquet_c5_quad_growth as g
    g.pivot=robust
    d=search((932,2,load(BASE)['rows'][931]['layers'][1],v,4000));print(d,flush=True)
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
