"""Positive shared lengths and exact frames on outer-anchored five-link belts."""
from collections import Counter
from functools import cache
from pathlib import Path
from flint import ctx
from parquet_c5_five_rims import OUT,load,save,V,trig
from parquet_c5_five_anchors import tri_cos,REAL
from parquet_c5_quad import SEED
from parquet_c5_anchored import trace
from parquet_c5_anchored_five_layers import frames,disk
from parquet_sixty_53334_first import patch,positive_lengths,intrinsic_steps,ImpossibleLengths,exact_simplex,closure_matrix
from parquet_hp_window import quad_domain,boundary_transfer
from parquet_layer_links import fold_id
from parquet_rim10_search_topology import Invalid
from parquet_sixty_single_quad_completion import IncompatiblePanels

ROOT=OUT.parent/'tmp'/'parquet-c5-five-anchor-growth'
ANG=OUT/'parquet-c5-five-rim-anchors.json.gz'
LEN=OUT/'parquet-c5-five-anchored-lengths.json.gz'
SLOTS=(('c',0),('c',1),('p',0),('c',2),('p',1),('c',3),('p',2),('c',4),('p',3),('c',5),('p',4))
def layer(l):
    e,c=tuple(map(tuple,l[0])),tuple(map(tuple,l[1]))
    assert e[0]==() and all(e[1:])
    return e[1:],c
@cache
def positive(l):
    e,c=l;faces=patch(e,c,SLOTS)
    faces[0]=tuple((k,5) for k,_ in faces[0])
    rows=[];edges={}
    for face in faces:
        xy=({},{})
        for (e,_),v in zip(face,intrinsic_steps(tuple(l for _,l in face)),strict=True):
            j=edges.setdefault(e,len(edges))
            for a,b in zip(xy,v):
                if b!=0:a[j]=b
        rows.extend(xy)
    try:positive_lengths(rows,len(edges))
    except ImpossibleLengths:return False
    except (ValueError,ArithmeticError):return exact_simplex(closure_matrix(faces)[1])[0] is not None
    return True

def length_case(row):
    with ctx.workprec(192):
        res=[]
        for a in row['anchors']:
            layers=[l for l in a['layers'] if positive(layer(l))]
            if layers:res.append(dict(a,layers=layers))
        return dict(row,anchors=res)

def edge_folds(r,a):
    j=a['corner'];side=a['side'];state=r[j][::(-1 if side else 1)]
    x=tri_cos(*a['outer_star'],True)
    ca,sa=trig(state[0],True);cm,sm=trig(state[1],True);cb,sb=trig(state[-1],True);cf,sf=trig(5,True)
    x=(x*sa*sm+ca*cm-cf*cb)/(sf*sb)
    i=j-side;es=[None]*5;es[i]=x
    for k in reversed(range(1,i+1)):
        f=r[k][::-1];l,h=quad_domain(5,f)
        if not (REAL.lt(l,es[k]) and REAL.lt(es[k],h)):return
        es[k-1]=boundary_transfer(5,f,es[k])
    for k in range(i+1,5):
        f=r[k];l,h=quad_domain(5,f)
        if not (REAL.lt(l,es[k-1]) and REAL.lt(es[k-1],h)):return
        es[k]=boundary_transfer(5,f,es[k-1])
    from parquet_c5_anchored_five import point
    fd=tuple(map(fold_id,es))
    if not point(fd[-1],fd[0]):return
    return fd

def run_lengths(n):
    from multiprocessing import Pool
    rows=load(ANG)
    with Pool(n,maxtasksperchild=30) as p:res=list(p.imap_unordered(length_case,rows,chunksize=1))
    res.sort(key=lambda q:q['number'])
    save(LEN,res)
    print('anchored rings, marks, assignments:',sum(bool(q['anchors']) for q in res),sum(len(q['anchors']) for q in res),
          sum(len(a['layers']) for r in res for a in r['anchors']))

def exact_groups(row):
    i=row['number'];r=tuple(map(tuple,row['ring']))
    if not row['anchors']:return dict(number=i,counts={},groups=[])
    with ctx.workprec(160):
        seen={};stats=Counter()
        for n,a in enumerate(row['anchors']):
            ids=edge_folds(r,a)
            if ids is None:stats['seed collapse']+=1;continue
            if ids not in seen:
                try:frames(r,ids)
                except IncompatiblePanels:
                    seen[ids]=None;stats['parallel seed neighbors']+=1
                else:seen[ids]=dict(anchors=[],layers=set())
            g=seen[ids]
            if g is None:continue
            g['anchors'].append(n);g['layers'].update(layer(l) for l in a['layers'])
        groups=[dict(anchors=g['anchors'],layers=sorted(g['layers'])) for g in seen.values() if g is not None]
        return dict(number=i,counts=stats,groups=groups)

EXACT=OUT/'parquet-c5-five-anchored-exact.json.gz'
def groups(n):
    from multiprocessing import Pool
    rows=load(LEN)
    with Pool(n,maxtasksperchild=6) as p:res=list(p.imap_unordered(exact_groups,rows,chunksize=1))
    res.sort(key=lambda q:q['number'])
    save(EXACT,res)
    print(sum(bool(r['groups']) for r in res),sum(len(r['groups']) for r in res),
          sum(len(g['layers']) for r in res for g in r['groups']))

@cache
def reference(i,g):
    row=load(LEN)[i]
    group=load(EXACT)[i]['groups'][g]
    r=tuple(map(tuple,row['ring']))
    return r,edge_folds(r,row['anchors'][group['anchors'][0]])

def grow(job):
    i,j,g,rows,limit=job
    path=ROOT/f'{i}.{j}-{g}.{limit}.json.gz'
    if path.exists():return
    with ctx.workprec(160):
        r,ids=reference(i,j);verdict=[];maps={}
        for k,(ee,cc) in enumerate(rows):
            edges=tuple(map(tuple,ee));c=tuple(map(tuple,cc));corners=(c[:2],*((w,) for w in c[2:]))
            try:fs=disk(r,(edges,corners),ids)
            except (IncompatiblePanels,Invalid):stats={'incompatible':1}
            else:
                stats,found,free=trace(fs,False,limit)
                maps.update(found)
            verdict.append(dict(stats))
        save(path,dict(start=g,counts=verdict,maps=maps))
    return list(verdict)

def sweep(n,limit,take):
    from multiprocessing import Pool
    ROOT.mkdir(parents=True,exist_ok=True)
    out=load(EXACT)
    jobs=[(i,j,k,g['layers'][k:k+8],limit) for i,r in enumerate(out) for j,g in enumerate(r['groups']) for k in range(0,len(g['layers']),8)]
    if take:jobs=jobs[:take]
    print('jobs',len(jobs),flush=True)
    with Pool(n,maxtasksperchild=15) as pool:
        for _ in pool.imap_unordered(grow,jobs,chunksize=1):pass
    totals=Counter();maps={}
    for i,j,g,_,limit in jobs:
        d=load(ROOT/f'{i}.{j}-{g}.{limit}.json.gz')
        maps.update(d['maps'])
        for v in d['counts']:totals.update(v)
    print(totals,len(maps))
    if not take:save(OUT/f'parquet-c5-five-anchored-growth-{limit}.json.gz',dict(totals=totals,maps=maps))

if __name__=='__main__':
    import sys
    n=int(sys.argv[1])
    if len(sys.argv)==2:run_lengths(n)
    elif sys.argv[2]=='groups':groups(n)
    else:sweep(n,int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else None)
