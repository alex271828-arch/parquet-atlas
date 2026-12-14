"""Anchored fold cycles, whole-face layers and continuations for pass six."""
from collections import Counter
from functools import cache
from math import prod
from pathlib import Path
import argparse

from flint import ctx
from parquet_c20_belts import closed_rings, dihedral_counts, oriented_stars, representatives
from parquet_gj_angle_checks import fold_cosine
from parquet_hp_window import quad_domain, transfer
from parquet_mixed_chains import REAL, quad_step, Undecided
from parquet_hp_outer import ball,sin_from_cos
from parquet_face_domains import get_catalogue
from parquet_layer_belts import layer_spokes, layer_word_domains
from parquet_layer_links import fold_id, fold_cosine as decode_fold, outer_link
from parquet_belt_symmetry import belt_symmetries
from parquet_octagon_layers import linked_assignments, orbit
from parquet_z_3344_paired_anchors import load, save
from parquet_z_trivalent import RETIRED
from parquet_z_trivalent_layers import restricted_gap
from parquet_z_trivalent_totals import OUT
from parquet_sixty_single_quad_completion import _frames, IncompatiblePanels
from parquet_sixty_33443_rim_screen import first_disk
from parquet_rim10_search_topology import Invalid, encode
from parquet_sixty_43343_interval import IntervalSurface
from parquet_c16_direct_caps import pivot
from parquet_rim10_realization import certify_realization
from parquet_c20_collar import code
from parquet_c10_residual import covered

N=6
SEED=(N,)*N
LABELS=frozenset((3,4,5,6))
FANS=oriented_stars(N,sorted(LABELS))
BUDGET=get_catalogue(RETIRED|{(k,)*k for k in (8,10,12,16,20)})
WORDS=frozenset({(n,)*n for n in LABELS}|{(3,3,6,6),(6,3,3,6),(6,6,3,3),(3,6,6,3),(3,6,3,6),(6,3,6,3)})
ROOT=OUT.parent/'tmp'/'parquet-c6-anchored'
BELTS=OUT/'parquet-c6-anchored-belts.json'
LAYERS=OUT/'parquet-c6-anchored-layers.json.gz'
VERDICTS=OUT/'parquet-c6-anchored-closures.json.gz'

@cache
def window(f):
    if len(f)==2:
        t=fold_cosine(N,*f)
        return t,t
    return quad_domain(N,f)

def match(a,b):
    l,h=window(a[::-1]);p,q=window(b)
    if l==h and p==q:return l==p
    return REAL.lt(l,q) and REAL.lt(p,h)

def hinges(r):
    j=next(i for i,v in enumerate(r) if len(v)==2)
    x=initial=window(r[j])[0]
    out=[None]*N
    for k in range(N):
        i=(j+k)%N
        f=r[i]
        l,h=window(f)
        if len(f)==2:
            if l!=x:return None
            x=window(f[::-1])[0]
        else:
            if not REAL.lt(l,x) or not REAL.lt(x,h):return None
            x=transfer(N,f,x)
        out[i]=fold_id(x)
    return tuple(out) if x==initial else None

def interval_admissible(ring):
    anchors=[i for i,f in enumerate(ring) if len(f)==2]
    for j,k in zip(anchors,anchors[1:]+[N+anchors[0]]):
        x=ball(window(ring[j][::-1])[0])
        fold=(x,sin_from_cos(x))
        for i in range(j+1,k):
            try:fold=quad_step(N,ring[i%N],fold,False)
            except Undecided:break
            if fold is None:return False
        else:
            if not fold[0].overlaps(ball(window(ring[k%N])[0])):return False
    return True

def angular():
    endpoint={a:tuple(b for b in FANS if a[-1]==b[0] or {a[-1],b[0]}=={3,6}) for a in FANS}
    local={a:tuple(b for b in row if match(a,b)) for a,row in endpoint.items()}
    rings=representatives(closed_rings(local,N))
    assert len(rings)==dihedral_counts(local,N)['up_to_dihedral']
    anchored=[r for r in rings if any(len(f)==2 for f in r)]
    candidates=[r for r in anchored if interval_admissible(r)]
    valid=[r for r in candidates if hinges(r) is not None]
    result=dict(endpoint=dihedral_counts(endpoint,N),local=dihedral_counts(local,N),raw_anchored=len(anchored),interval_anchored=len(candidates),belts=valid)
    save(BELTS,result)
    print(len(rings),'local;',len(anchored),'anchored;',len(valid),'cyclic',flush=True)
    return result

@cache
def allowed(labels,folds):
    return outer_link(labels,tuple(map(decode_fold,folds))) and restricted_gap(labels,folds,LABELS)

def firstlayers(row):
    i,r=row
    ring=tuple(map(tuple,r))
    panels,wedges=layer_word_domains(ring,BUDGET)
    assert all(set(w)<=LABELS for domains in (panels,wedges) for ws in domains for w in ws)
    spokes=layer_spokes(SEED,ring)
    group=belt_symmetries(SEED,ring)
    def check_link(labels,cosines):
        return allowed(labels,tuple(map(fold_id,cosines)))
    results={min(orbit(item,group)) for item in linked_assignments(ring,panels,wedges,spokes,check_link)}
    return dict(id=i,raw=prod(len(ws) for ws in (*panels,*wedges)),layers=sorted(results))

@cache
def fr(r):
    return _frames(r,hinges(r),SEED)

def inverse_tt(s):
    # Both endpoint fans 6,6,3 are already full: a fourth sector makes
    # zero defect. A sufficiently shallow symmetric edge bevel produces
    # two Z faces of degrees <=4, each with at least one trivalent corner.
    # Their two untouched triangle vertices each lie on an original C6.
    hexagons={i for i,f in enumerate(s.facets) if f.word==SEED}
    if len(hexagons)<2:return False
    tips={v for f in s.facets if f.word==(3,3,3) for v in f.ring}
    return any(a in tips and b in tips and (b,a) in s.halfedges and s.halfedges[b,a][0] in hexagons
               for i in hexagons for a,b in zip(s.facets[i].ring,s.facets[i].ring[1:]+s.facets[i].ring[:1]))

def trace(fs, reverse, limit):
    stats=Counter();models={};free=[]
    stack=[fs]
    while stack and stats['visited']<limit:
        fs=stack.pop();stats['visited']+=1
        try:s=IntervalSurface(fs)
        except Invalid:
            stats['invalid']+=1;continue
        if covered(s):
            stats['rerooted']+=1;continue
        if inverse_tt(s):
            stats['inverse']+=1;continue
        if not s.starts:
            faces=[(f.ring,f.word) for f in fs]
            k=code(faces)
            if k not in models:
                result=certify_realization(fs)
                assert result['status'] in ('realized','infeasible')
                models[k]=dict(**result,faces=faces)
            stats['closed']+=1;continue
        p=pivot(s,reverse,words=WORDS)
        if p is None:
            stats['free']+=1
            free.append(fs)
            continue
        edge,opts=p
        if not opts: stats['empty']+=1
        stack.extend(s.advance(edge,c) for c in opts)
    stats['pending']=len(stack)
    return stats,models,free

def search(job):
    i,j,ring,layer,reverse,limit=job
    path=ROOT/f'{i}.{j}.{int(reverse)}.json.gz'
    if path.exists():
        d=load(path)
        if d['limit']>=limit or not d['stats'].get('pending'):return d['stats']
    with ctx.workprec(192):
        e,c=layer
        try:
            root=encode(first_disk(dict(edge_words=tuple(map(tuple,e)),corner_words=tuple(map(tuple,c))),fr(tuple(map(tuple,ring))),SEED))
        except (IncompatiblePanels,Invalid):
            stats,models,free={'incompatible':1},{},[]
        else:stats,models,free=trace(root,reverse,limit)
    save(path,dict(id=i,layer=j,stats=dict(stats),models=models,free=free,limit=limit))
    return stats

def main():
    from concurrent.futures import ProcessPoolExecutor
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=('angular','layers','search','collect'))
    ap.add_argument('--workers',type=int,default=3)
    ap.add_argument('--limit',type=int,default=3000)
    ap.add_argument('--reverse',action='store_true')
    args=ap.parse_args()
    if args.stage=='angular':
        with ctx.workprec(192):angular()
        return
    belts=load(BELTS)['belts']
    if args.stage=='layers':
        with ProcessPoolExecutor(args.workers) as pool:rows=list(pool.map(firstlayers,enumerate(belts,1)))
        save(LAYERS,rows)
        print(len(rows),sum(len(r['layers']) for r in rows),flush=True)
        return
    rows=load(LAYERS)
    jobs=[(d['id'],j,belts[d['id']-1],v,args.reverse,args.limit) for d in rows for j,v in enumerate(d['layers'],1)]
    if args.stage=='search':
        ROOT.mkdir(exist_ok=True,parents=True)
        with ProcessPoolExecutor(args.workers) as pool:
            stats=Counter()
            for x in pool.map(search,jobs,chunksize=1):stats.update(x)
        print(stats,flush=True)
    else:
        records={};models={};free={}
        for i,j,*_ in jobs:
            f=load(ROOT/f'{i}.{j}.0.json.gz');b=load(ROOT/f'{i}.{j}.1.json.gz')
            assert not f['stats'].get('pending') and not b['stats'].get('pending')
            assert set(f['models'])==set(b['models']) and bool(f['free'])==bool(b['free'])
            models.update(f['models'])
            if f['free']:free[f'{i}.{j}']=f['free']
            records[f'{i}.{j}']=dict(forward=f['stats'],backward=b['stats'],models=sorted(f['models']))
        save(VERDICTS,dict(layers=records,models=models,free=free))
        print(len(records),len(free),len(models),flush=True)

if __name__=='__main__':main()
