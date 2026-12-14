"""Grow the isolated four-valent pentagon collars at their exact folds."""
from functools import cache
from collections import Counter
from itertools import product
from pathlib import Path
from flint import ctx

from parquet_c5_quad import SEED,LABELS,WORDS,BASE,load,save,OUT
from parquet_c6_quad import reduce_path
from parquet_mixed_chains import REAL,tri_cos
from parquet_hp_window import boundary_transfer,quad_domain
from parquet_hp_outer import ball
from parquet_sixty_44444_frames import fixed_choices
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_single_quad_completion import _frames,IncompatiblePanels
from parquet_layer_links import fold_id
from parquet_rim10_search_topology import encode,Invalid
from parquet_sixty_43343_interval import IntervalSurface
from parquet_c16_direct_caps import pivot
from parquet_c10_residual import covered
from parquet_c20_collar import code
from parquet_rim10_realization import certify_realization,exact_expression
from parquet_sixty_q27_exact_read import read_exact

ROOT=OUT.parent/'tmp'/'parquet-c5-quad'
FOLDS=OUT/'parquet-c5-quad-folds.json.gz'
VERDICTS=OUT/'parquet-c5-quad-closures.json.gz'

@cache
def tri_values():
    return {fold_id(x):x for a,b,c in product(LABELS,repeat=3)
            if 2*(a*b+b*c+a*c)>a*b*c
            and REAL.lt(-1,x:=tri_cos(a,b,c,True)) and REAL.lt(x,1)}

def guess(ring,row):
    from parquet_sixty_44444_intervals import transfer
    from flint import arb
    lo,hi,d=row['bracket']
    left,right=arb(lo)/d,arb(hi)/d
    a,b=(left,(1-left*left).sqrt()),(right,(1-right*right).sqrt())
    es=[]
    for s in ring:
        a,b=(transfer(5,s,q) for q in (a,b));es.append(a[0].union(b[0]))
    chain=tuple((5,s) for s in ring)
    for i in range(5):
        rot=chain[i:]+chain[:i]
        red=reduce_path(rot)
        if len(red)==1:
            for x in fixed_choices(*red[0]):
                if es[i-1].overlaps(ball(x)):yield (i-1)%5,x
    from parquet_hp_outer import spokes
    from parquet_gj_angle_checks import c,s
    for i,f in enumerate(ring):
        a,m,b=f
        hs=spokes(5,f,es[i-1],es[i])
        cand=list(fixed_choices(5,f)) if es[i-1].overlaps(es[i]) else []
        cand.extend(tri_values().values())
        for x in cand:
            if es[i].overlaps(ball(x)):yield i,x
        for x in tri_values().values():
            for j,l,r,t,h in ((i,a,b,f,hs[0]),((i-1)%5,b,a,f[::-1],hs[1])):
                if h.overlaps(ball(x)):
                    v=(x*s(l)*s(m)+c(l)*c(m)-c(5)*c(r))/(s(5)*s(r))
                    if es[j].overlaps(ball(v)):yield j,v

def recover(row):
    ring=tuple(map(tuple,row['ring']))
    for j,x in guess(ring,row):
        es=[None]*5;es[j]=x
        for displacement in range(1,6):
            i=(j+displacement)%5;p=es[i-1];f=ring[i]
            l,h=quad_domain(5,f)
            if not REAL.lt(l,p) or not REAL.lt(p,h):break
            y=boundary_transfer(5,f,p)
            if displacement<5:es[i]=y
            elif y==x:return [exact_expression(z) for z in es]

def folds():
    with ctx.workprec(224):
        result={row['belt']:recover(row) for row in load(BASE)['rows'] if row.get('layers')}
    print('unrecovered:',[k for k in result if not result[k]])
    save(FOLDS,result)


def trace(fs,reverse,limit):
    stats=Counter();models={};free=[]
    stack=[fs]
    while stack and stats['visited']<limit:
        fs=stack.pop();stats['visited']+=1
        try:s=IntervalSurface(fs)
        except Invalid:
            stats['invalid']+=1;continue
        if covered(s):
            stats['rerooted']+=1;continue
        if not s.starts:
            faces=[(f.ring,f.word) for f in fs]
            k=code(faces)
            if k not in models:
                metric=certify_realization(fs)
                assert metric['status'] in ('realized','infeasible')
                models[k]=dict(**metric,faces=faces)
            stats['closed']+=1;continue
        p=pivot(s,reverse,words=WORDS)
        if p is None:
            stats['free']+=1;free.append(fs);continue
        edge,opts=p
        if not opts:stats['empty']+=1
        stack.extend(s.advance(edge,c) for c in opts)
    stats['pending']=len(stack)
    return dict(stats),models,free

@cache
def frames(i):
    fs=load(FOLDS)[str(i)]
    return _frames(tuple(map(tuple,load(BASE)['rows'][i-1]['ring'])),
                   tuple(fold_id(read_exact(x)) for x in fs),SEED)
def search(job):
    i,j,layer,reverse,limit=job
    file=ROOT/f'{i}.{j}.{int(reverse)}.json.gz'
    if file.exists():
        d=load(file)
        if not d['stats'].get('pending') or d['limit']>=limit:return d['stats']
    with ctx.workprec(192):
        e,c=map(lambda v:tuple(map(tuple,v)),layer)
        try:
            root=encode(first_disk(dict(edge_words=e,corner_words=c),frames(i),SEED))
        except (IncompatiblePanels,Invalid):
            stats,m,free=dict(incompatible=1),{},[]
        else:
            stats,m,free=trace(root,reverse,limit)
    save(file,dict(stats=stats,models=m,free=free,limit=limit))
    return stats
def run(mode,processes,limit):
    from multiprocessing import Pool
    fs=load(FOLDS);rows=load(BASE)['rows']
    ROOT.mkdir(exist_ok=True,parents=True)
    jobs=[(r['belt'],j,l,v,limit) for r in rows if fs.get(str(r['belt']))
          for j,l in enumerate(r['layers'],1) for v in (False,True)]
    if mode=='search':
        with Pool(processes,maxtasksperchild=256) as p:
            totals=Counter()
            for d in p.imap_unordered(search,jobs,chunksize=6):totals.update(d)
        print(totals)
    else:
        records={};models={};free={};missing=[]
        for i,j,l,reverse,lim in jobs[::2]:
            files=[ROOT/f'{i}.{j}.{v}.json.gz' for v in (0,1)]
            if not all(f.exists() for f in files):
                missing.append([i,j]);continue
            ds=[load(f) for f in files]
            a,b=ds
            assert not a['stats'].get('pending') and not b['stats'].get('pending')
            assert a['models'].keys()==b['models'].keys() and bool(a['free'])==bool(b['free'])
            key=f'{i}.{j}';models.update(a['models'])
            records[key]=dict(forward=a['stats'],reverse=b['stats'],types=sorted(a['models']))
            if a['free']:free[key]=a['free']
        save(VERDICTS,dict(rows=records,models=models,free=free,missing=missing))
        print(len(records),len(models),len(free))
if __name__=='__main__':
    import sys
    if sys.argv[1]=='folds':folds()
    else:run(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
