"""Insert rectangular panels between two Z short bases in a five-word angular map.

Enumerate a simultaneous family at vertex-disjoint parent edges, with distinct
T caps. At each end choose ANY triangular sector opposite the edge. In the two
intervals cut by this sector and the edge there must be either one sector or
two 3s. Indeed the new endpoint already has 210 degrees from R and the Z.
The bank sectors can be arbitrary. If both intervals are singletons, their
labels agree by trivalent fold matching on the new 4,6 edge.

This program reads only Z plus its boundary. Its negatives are necessary
tests. A survivor still requires an admissible B-opening and a strict fan.
"""
from pathlib import Path
import sys,json
from collections import Counter
from itertools import product
import argparse
from time import monotonic
U=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(U))
from census import (phase,CoreTopology,fuse,bevels,wheels,load_maps,dump_maps)
from from_z import map_code
from parquet_pass_b_ridge_parents import face_topology,remove_bevel,canonical
from fold_test import valid
from length_test import matrix,feasible
SOURCE=U.parents[1]/'output/z-universal/strict/terminal-growth/sources'
WORK=U.parents[1]/'tmp/b-universal/five/walls'
def parents():
    for src in (SOURCE/'boundary/no-z.jsonl',SOURCE/'generation/types.jsonl'):
        with src.open() as f:
            for line in f:
                faces=json.loads(line)['faces']
                yield map_code([(tuple(v),tuple(w))for v,w in faces],None)

def available(c):
    a,n,o,fs,vs,v,f=face_topology(c)
    def end(d):
        s=vs[v[d]]
        j=s.index(d)
        # The bank edge lies between the sectors of d and s[j+1].
        s=s[j+1:]+s[:j+1]
        for h in range(1,len(s)-1):
            g=s[h]
            if len(fs[f[g]])!=3:continue
            L=[a[i]for i in s[:h]]
            R=[a[i]for i in s[h+1:]]
            if all(len(u)==1 or u==[3,3] for u in (L,R)):
                if len(L)==len(R)==1 and L!=R:continue
                yield g
    for d,e in enumerate(o):
        if d>e:continue
        for p,q in product(end(d),end(e)):
            if f[p]==f[q]:continue
            yield (1<<v[d])|(1<<v[e]),(1<<f[p])|(1<<f[q]),(d,p,q)
def subsets(options,start=0,vm=0,fm=0):
    for i in range(start,len(options)):
        vv,ff,x=options[i]
        if vv&vm or ff&fm:continue
        yield (x,)
        for tail in subsets(options,i+1,vm|vv,fm|ff):
            yield (x,)+tail
def insert(c,ss):
    a,n,o=map(list,zip(*c))
    for d,p,q in ss:
        e=o[d]
        x,y,z,w,u,v=range(len(n),len(n)+6)
        for corner,i in ((q,u),(p,v)):
            n[n.index(corner)]=i
            a[corner]=6
        n.extend((y,z,w,x,q,p))
        a.extend((4,4,4,4,6,6))
        o[d],o[e]=y,w
        o.extend((u,d,v,e,x,z))
    raw=list(zip(a,n,o))
    # The two cross edges are R sides 0 and 2. Remove in reverse order.
    undo=raw
    for i in range(len(ss)-1,-1,-1):
        x=len(c)+6*i
        undo,_=remove_bevel(undo,[x,x+1,x+2,x+3],0)
    assert undo==c
    return canonical(a,n,o)
def possible(t):
    # Necessarily some inverse clips/splits/bevels affect a T, A or Z.
    if bevels.sites(tuple(zip(t.label,t.follow,t.twin))):return True
    for s in t.stars:
        if tuple(t.label[d] for d in s) in ((3,)*5,(3,)*4,(3,4)*2,(4,3)*2,(3,5)*2,(5,3)*2):
            return True
    return False

def solve():
    phase.install()
    found=set()
    stats=Counter()
    raw=Counter()
    for c in parents():
        stats['inputs']+=1
        options=list(available(c))
        stats['inputs_with_candidate']+=bool(options)
        for ss in subsets(options):
            raw[len(ss)]+=1
            found.add(insert(c,ss))
    stats['distinct_children']=len(found)
    survivors=set()
    for b in sorted(found):
        t=CoreTopology(b)
        if wheels.wheels(t) or fuse(b)!=b or bevels.suppress(b)!=b: continue
        stats['reduced']+=1
        if not possible(t):continue
        stats['with_inverse_site']+=1
        if not valid(t):continue
        stats['passes_local_folds']+=1
        cols,slots=matrix(t)
        if feasible(cols,set(range(len(cols)-len(slots))),set(slots.values())):continue
        stats['without_positive_metric']+=1
        survivors.add(b)
    return dict(counts=stats,raw_by_walls=raw), survivors

def generate_cores(ns):
    from multiprocessing import get_context
    from census import generate
    import certify_small
    from from_z import base
    with get_context("fork").Pool(ns.workers) as pool:
        generate(WORK/'bases.json.gz',WORK,pool)
    ns.input=WORK/'survivors.json.gz'
    ns.out=WORK
    certify_small.run(ns)
    cores=load_maps(WORK/'certified.json.gz')
    kept={base(c)for c in cores}
    assert kept<=load_maps(WORK/'bases.json.gz')
    assert set(json.loads((WORK/'certified.json').read_text())['outcomes'])<={'strict','excluded'}
    dump_maps(WORK/'productive.json.gz',kept)
    print(len(kept),'bases',len(cores),'cores')

def main():
    if not __debug__:raise RuntimeError('assertions required')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cores',action='store_true')
    ap.add_argument('--workers',type=int,default=2)
    ns=ap.parse_args()
    start=monotonic()
    report,survivors=solve()
    WORK.mkdir(parents=True,exist_ok=True)
    (WORK/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    dump_maps(WORK/'bases.json.gz',survivors)
    print(report,'seconds',round(monotonic()-start,1))
    if ns.cores:generate_cores(ns)
if __name__=='__main__':main()

