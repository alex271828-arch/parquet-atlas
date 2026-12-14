"""Grow full measured layers at fixed angular rings with a pentavalent seed corner."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from itertools import product
import argparse
from flint import ctx
from parquet_c5_anchored import SEED,ROOT,BUDGET,OUT,allowed,trace,save,load
from parquet_c5_anchored_five import prep,BELTS
from parquet_belt_symmetry import belt_symmetries
from parquet_layer_links import cross,dot,convex,extra_rays,fold_id,fold_cosine
from parquet_mixed_chains import REAL,trig
from parquet_rim8_frames import edge_directions,neg,neighbor_normal,unit,combination,vector_id
from parquet_rim8_boundary import oriented_disk
from parquet_rim10_search_topology import encode,Invalid
from parquet_sixty_single_quad_completion import IncompatiblePanels
from parquet_trivalent_panel_screen import flip_panel

LAYERS=OUT/'parquet-c5-anchored-five-layers.json.gz'
@cache
def frames(r,edge_folds=None,seed=SEED):
    if edge_folds is None:edge_folds=prep(r)
    n=len(seed)
    assert len(edge_folds)==len(r)==n
    zero,one=REAL(0),REAL(1)
    base=((zero,zero,-one),(one,zero,zero))
    ds=edge_directions(base,seed);res=[base]
    incoming=[None]*n;outgoing=[None]*n
    for i,d in enumerate(ds):
        j=(i+1)%n;first=neg(d);u=neighbor_normal(base[0],first,fold_cosine(edge_folds[i]))
        ca,sa=trig(r[i][-1],True);cb,sb=trig(r[j][0],True)
        outgoing[i]=combination(-ca,first,sa,cross(u,first))
        incoming[j]=combination(cb,first,sb,cross(u,first))
        res.append((u,first))
    corner_normals=[]
    for i,f in enumerate(r):
        a,b=incoming[i],outgoing[i]
        rays=[a]
        if len(f)==4:
            anchor=(a,neg(ds[i-1]),ds[i],b)
            assert convex(anchor)
            m=extra_rays(anchor,dot(a,b),f[2],f[1])
            assert m is not None and convex((*anchor,m))
            rays.append(m)
        if len(f)==2:
            assert a==b
        else:rays.append(b)
        new=[]
        for j,(v,w) in enumerate(zip(rays,rays[1:])):
            assert dot(v,w)==trig(f[j+1],True)[0]
            normal=unit(cross(v,w))
            res.append((normal,v));new.append(normal)
        corner_normals.append(new)
    if len({vector_id(n) for n,_ in res})!=len(res):raise IncompatiblePanels
    slots=[];normals=[]
    for i in range(n):
        for j,u in enumerate(corner_normals[i]):
            slots.append((i,j));normals.append(u)
        slots.append((i,-1));normals.append(res[i+1][0])
    folds=tuple(fold_id(-dot(normals[i-1],n)) for i,n in enumerate(normals))
    return tuple(res),tuple(slots),folds

def orbit(row,g):
    p,c=row
    for k,d in g:
        if d==1:
            yield p[k:]+p[:k],c[k:]+c[:k]
        else:
            yield tuple(flip_panel(p[(k-i-1)%5]) for i in range(5)),tuple(
                tuple(w[:1]+w[:0:-1] for w in c[(k-i)%5][::-1]) for i in range(5))

def layers(r):
    try: _,slots,folds=frames(r)
    except IncompatiblePanels:return []
    g=belt_symmetries(SEED,r)
    T=(3,3,3)
    raw=[BUDGET.edge_words(r[i][-1],r[(i+1)%5][0]) if j<0 else BUDGET.corner_words(r[i][j+1]) for i,j in slots]
    domain=[(None,tuple(a for a in ds if a!=T)) if j<0 and T in ds else (ds,) for (i,j),ds in zip(slots,raw)]
    results=set();n=len(slots)
    @cache
    def transition(i,j,a,b):
        t=(j-i)%n or n
        return allowed((a,)+(3,)*(t-1)+(b,),tuple(folds[(i+k)%n] for k in range(1,t+1)))
    for v in product(*domain):
        if any(w==() for w in v):continue
        act=[i for i,z in enumerate(v) if z is not None]
        assert act
        ord0=min(range(len(act)),key=lambda k:len(v[act[k]]))
        act=act[ord0:]+act[:ord0]
        def first(i,w):return w[-1] if slots[i][1]<0 else w[1]
        def last(i,w):return w[2] if slots[i][1]<0 else w[-1]
        path=[T]*n
        def choose(k):
            if k==len(act):
                i,j=act[-1],act[0]
                if transition(i,j,last(i,path[i]),first(j,path[j])):
                    pp=[None]*5;cc=[[] for f in r]
                    for w,(a,b) in zip(path,slots):
                        if b<0:pp[a]=w
                        else:cc[a].append(w)
                    results.add(min(orbit((tuple(pp),tuple(map(tuple,cc))),g)))
                return
            i=act[k-1];j=act[k]
            for w in v[j]:
                if k and not transition(i,j,last(i,path[i]),first(j,w)):continue
                path[j]=w;choose(k+1)
        choose(0)
    return sorted(results)

def disk(r,row,edge_folds=None,seed=SEED):
    p,c=row
    entries=[tuple(((0,i),label) for i,label in enumerate(seed))]
    for i,w in enumerate(p):
        j=(i+1)%len(seed)
        keys=[(0,i),(1,i,len(c[i])),*((2,i,h) for h in range(len(w)-3)),(1,j,0)]
        entries.append(tuple(zip(keys,(w[1],w[0],*w[:1:-1]),strict=True)))
    for i,cc in enumerate(c):
        for j,w in enumerate(cc):
            keys=[(1,i,j),*((3,i,j,k) for k in range(len(w)-2)),(1,i,j+1)]
            entries.append(tuple(zip(keys,w,strict=True)))
    return encode(oriented_disk((entries,None),frames(r,edge_folds,seed)[0],join_coincident_rays=True))

def work_layer(job):
    i,r=job
    from parquet_c5_anchored_five_screen import check
    with ctx.workprec(192):return dict(id=i,layers=check(tuple(map(tuple,r))))

def work_search(job):
    i,j,r,row,reverse,limit=job
    path=ROOT/f'five-{i}.{j}.{int(reverse)}.json.gz'
    if path.exists():
        d=load(path)
        if not d['stats'].get('pending') or d['limit']>=limit:return d['stats']
    with ctx.workprec(192):
        try:root=disk(tuple(map(tuple,r)),row)
        except (IncompatiblePanels,Invalid):
            s,m,f={'incompatible':1},{},[]
        else:
            s,m,f=trace(root,reverse,limit)
    save(path,dict(id=i,layer=j,stats=dict(s),models=m,free=f,limit=limit))
    return s

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=('layers','search'))
    ap.add_argument('--workers',type=int,default=3);ap.add_argument('--limit',type=int,default=100)
    ap.add_argument('--reverse',action='store_true')
    args=ap.parse_args()
    rings=load(OUT/'parquet-c5-anchored-five-fixed.json.gz')['groups'].get('strict_fixed',[])
    if args.stage=='layers':
        with ProcessPoolExecutor(args.workers) as pool:data=list(pool.map(work_layer,enumerate(rings,1)))
        save(LAYERS,data)
        print(len(data),sum(len(x['layers']) for x in data))
    else:
        data=load(LAYERS)
        jobs=[(i,j,rings[i-1],v,args.reverse,args.limit) for row in data for i in (row['id'],) for j,v in enumerate(row['layers'],1)]
        stats=Counter()
        with ProcessPoolExecutor(args.workers) as pool:
            for s in pool.map(work_search,jobs):stats.update(s)
        print(stats)
if __name__=='__main__':main()
