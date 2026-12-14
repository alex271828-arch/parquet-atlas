"""Pass-10 continuation test outside the exhausted Z degree patterns.

A completed Z with a trivalent corner and maximum degree four is covered by
the earlier local Z certificates. In a partial surface, positive curvature
already bounds the possible degree at each known vertex. No global size cap
is used. Per-start work limits give explicitly unresolved starts.
"""
from collections import Counter
from functools import cache
from flint import ctx
from parquet_c10_anchored import frames
from parquet_c10_pent import ALLOWED, BASE
from parquet_c16_direct_caps import pivot
from parquet_rim10_search_topology import Invalid, angle_sum, encode
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_z_trivalent_totals import OUT,read
from parquet_c20_collar import code
from parquet_z_3344_paired_anchors import save
from parquet_rim10_realization import certify_realization

ZWORDS={w for w in ALLOWED if len(set(w))==2 and any(x==y for x,y in zip(w,w[1:]+w[:1]))}

def covered(s):
    if not any(f.word in ZWORDS for f in s.facets):
        return False
    sectors={}
    for f in s.facets:
        for v,a in zip(f.ring,f.word):
            sectors.setdefault(v,[]).append(a)
    outer={v for e in s.starts for v in e}
    def bound(v):
        k=sectors[v]
        if v not in outer:
            return len(k)
        return max(i for i in range(len(k),6) if angle_sum(tuple(k)+(3,)*(i-len(k)))<2)
    for f in s.facets:
        if f.word in ZWORDS and all(bound(v)<=4 for v in f.ring) and any(bound(v)<=3 for v in f.ring):
            return True
    return False

def tt_bevel(s):
    # The two decagons and a triangular tip already consume 348 degrees;
    # their link is closed at either endpoint in any continuation.
    decagons={i for i,f in enumerate(s.facets) if f.word==BASE}
    if len(decagons)<2:
        return False
    tips={v for f in s.facets if f.word==(3,3,3) for v in f.ring}
    for i in decagons:
        r=s.facets[i].ring
        for a,b in zip(r,r[1:]+r[:1]):
            if a in tips and b in tips and (b,a) in s.halfedges and s.halfedges[b,a][0] in decagons:
                return True
    return False

@cache
def initial_frames(i):
    return frames(tuple(map(tuple,read('parquet-c10-belts.json')['belts'][i-1]['sectors'])))

def check(job):
    i,j,layer,limit,folder,reverse=job
    from parquet_sixty_single_quad_completion import IncompatiblePanels
    from pathlib import Path
    path=Path(folder)/f'{i}-{j}.json.gz'
    if path.exists():
        from parquet_z_3344_paired_anchors import load
        prev=load(path)
        if prev['complete'] or prev['limit']>=limit:
            return prev['summary']
    stats=Counter()
    models={}
    with ctx.workprec(192):
        try:
            e,c=layer
            root=encode(first_disk(dict(edge_words=tuple(map(tuple,e)),corner_words=tuple(map(tuple,c))),initial_frames(i),BASE))
            stack=[root]
        except (IncompatiblePanels,Invalid):
            stack=[]
            stats['incompatible']+=1
        while stack and stats['visited']<limit:
            fs=stack.pop()
            stats['visited']+=1
            try:s=IntervalSurface(fs)
            except Invalid:
                stats['invalid']+=1
                continue
            if covered(s):
                stats['rerooted']+=1
                continue
            if tt_bevel(s):
                stats['inverse_tt']+=1
                continue
            if not s.starts:
                faces=[(f.ring,f.word) for f in fs]
                k=code(faces)
                if k not in models:
                    m=certify_realization(fs)
                    assert m['status'] in ('realized','infeasible')
                    models[k] = dict(**m,faces=faces)
                stats['closed']+=1
                continue
            p=pivot(s,reverse,words=ALLOWED)
            if p is None:
                stats['free']+=1
                continue
            edge,opts=p
            if not opts:
                stats['empty']+=1
            stack.extend(s.advance(edge,c) for c in opts)
        stats['pending']=len(stack)
        complete=not (stats['free'] or stack)
        summary=(i,j,complete,dict(stats))
        save(path,dict(complete=complete,limit=limit,summary=summary,models=models))
        return summary

if __name__=='__main__':
    import argparse
    from concurrent.futures import ProcessPoolExecutor
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=100)
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--reverse',action='store_true')
    a=parser.parse_args()
    folder=OUT/('parquet-c10-residual-tt-reverse' if a.reverse else 'parquet-c10-residual-tt')
    folder.mkdir(exist_ok=True)
    here={*range(57,73),*range(82,89),91}
    jobs=[(r['id'],j,l,a.limit,str(folder),a.reverse) for r in read('parquet-c10-anchored-layers.json') if r['id'] in here for j,l in enumerate(r['layers'],1)]
    jobs.sort(key=lambda x:(x[1],x[0]))
    with ProcessPoolExecutor(a.workers) as pool:
        for i,j,complete,stats in pool.map(check,jobs,chunksize=1):
            print(i,j,complete,stats,flush=True)
