"""Closed three-station search at square-dimer rings with a basal trapezoid."""
from fractions import Fraction
from functools import cache
from itertools import product
from flint import arb,ctx
from parquet_c6_quad_rims import Station,WORDS,LABELS,ADJACENT,gap_possible,read,OUT
from parquet_c6_pentagon_stations import WILD,menu
from parquet_c8_quad_opposite import test_end,ttt_spoke
from parquet_c8_quad_tzt import tztest,FarTriangle
from parquet_c10_dimer_rim import groups
from parquet_c10_dimer_cycle import verify_partition,Tip
from parquet_hp_outer import spokes
from parquet_octagon_33_rim import known_chain
from parquet_layer_links import dot
from parquet_trivalent_ring import trig_ball
from parquet_z_3344_paired_anchors import save
from parquet_z_4444_continuous_cover import obligations
from parquet_c6_square_cap import whole_cap

STATIONS=[(n,r) for n,r in groups() if n in ('TTT','TZT')]
BRACELETS=('TTZ','TZZ','ZZZ')
@cache
def get_station():
    return Station(read('parquet-c6-quad-angular.json.gz')['rings'][101])

def tip_choices(w,hs,basal):
    l,k=w
    opts=menu(l,tuple(hs[j] for j in k))
    if opts is WILD:return WILD
    result=[]
    for a,p,b,q,single in opts:
        if single:continue  # Z reroot or one of the separately exhausted T pins
        pair={(f[0],f[2]) for f in WORDS if f[1]==a} if single else product({x for x,y in ADJACENT if y==a},{y for x,y in ADJACENT if x==b})
        result.extend(Tip(u,a,p,b,q,v) for u,v in pair)
    return result

def horizontal(j,neighbor,side,ceiling):
    m=menu((4,3,neighbor),(j,side))
    if m is WILD:return None
    return [(a,l,'one' if single else 'two') for a,l,_,_,single in m if not l>ceiling]

def far_options(j,neighbor,tip,sector,accepted):
    if accepted is None:return None
    fan=(4,3,neighbor);folds=(j,tip)
    opts=menu(fan,folds)
    if opts is WILD:return None
    rays=known_chain(fan,folds);g=dot(rays[0],rays[-1])
    entries=[]
    for a,x,b,y,single in opts:
        keep=[entry for entry in accepted if entry[0]==a and entry[1].overlaps(x) and entry[2]==('one' if single else 'two')]
        if not keep:continue
        flagged=all(isinstance(entry,FarTriangle) for entry in keep)
        if single:
            labels={f[2] for f in WORDS if f[:2]==(sector,neighbor)};hinge=y
        else:
            ca,sa=trig_ball(a);cb,sb=trig_ball(b);hinge=(g-ca*cb)/(sa*sb)
            labels={v for u,v in ADJACENT if u==b}
        entries.append((a,x,[(n,hinge) for n in labels],flagged))
    return entries

def opposite(f,lu,rv):
    a,x=lu;b,y=rv
    if len(f)==3:return menu((a,f[2],b),(x,y))!=()
    la=menu((a,f[-1]),(x,));rb=menu((f[2],b),(y,))
    if la==() or rb==():return False
    if len(f)>4 or la is WILD or rb is WILD:return True
    return any((q,p) in ADJACENT and z.overlaps(t) for _,_,p,z,_ in la for q,t,_,_,_ in rb)

def join(left,right):
    if left is None or right is None:return True
    return any(not (s and t) and h.overlaps(j) and
               any(opposite(f,u,v) for f in WORDS if f[:2]==(a,b) for u in ls for v in rs)
               for a,h,ls,s in left for b,j,rs,t in right)

def states(i,n):
    st=get_station()
    a,b=(st.edges(Fraction(k,n)) for k in (i,i+1))
    x=a[-1].union(b[-1]);y=a[0].union(b[0])
    h,j=spokes(6,st.r[0],x,y)
    hset=j,h,h,j
    _,_,crown=obligations(hset,words=WORDS,allowed=LABELS,adjacent=ADJACENT,gap_possible=gap_possible)
    result={}
    for name,rim in STATIONS:
        letter=name[1];result[letter]=[]
        if not all(crown(p,q,r) for p,q,r in zip(rim,rim[1:],rim[2:])):continue
        left=tip_choices(rim[1],hset,letter=='Z')
        right=left if letter=='T' else tip_choices(rim[-2],hset,True)
        if left is WILD or right is WILD:
            result[letter]=[(None,None,None,None)];continue
        pairs=[(p,p) for p in left] if letter=='T' else ((p,q) for p,q in product(left,right) if p.right_sector==q.left_neighbor and p.right_neighbor==q.left_sector and p.right_fold.overlaps(q.left_fold))
        for p,q in pairs:
            l=horizontal(j,p.left_neighbor,p.left_fold,-y)
            r=horizontal(j,q.right_neighbor,q.right_fold,-y)
            if l and r:
                l=test_end(rim[1],hset,p,l,False);r=test_end(rim[-2],hset,q,r,True)
            if l and r and letter=='Z':
                l,r=tztest(x,y,p,q,l,r,seed=6)
                if not whole_cap(x,y,p,q,l,r):continue
            if l!=[] and r!=[] and (letter=='Z' or ttt_spoke(rim[1],hset,p,l,r)):
                left_out=far_options(j,p.left_neighbor,p.left_fold,p.left_sector,l)
                right_out=far_options(j,q.right_neighbor,q.right_fold,q.right_sector,r)
                result[letter].append((p,q,left_out,right_out))
    return result

def matches(t,letters):
    return any(join(a[3],b[2]) and join(b[3],c[2]) and join(c[3],a[2])
               for a,b,c in product(*(t[k] for k in letters)))

def part(job):
    todo,maxn=job
    with ctx.workprec(160):
        exc=[];allowed=[]
        while todo:
            i,n=todo.pop();t=states(i,n)
            ks=[s for s in BRACELETS if matches(t,s)]
            if not ks:exc.append((i,n))
            elif n==maxn:allowed.append((i,ks))
            else:todo.extend(((2*i,n*2),(2*i+1,n*2)))
        return exc,allowed

def run(maxn,workers,prior=0,skip_broad=0):
    exc=[];jobs=[];deferred=[]
    if prior:
        old=read(f'parquet-c6-square-stations-{prior}.json.gz')
        exc=list(map(tuple,old['excluded']));jobs=[]
        for i,k in old['kept']:
            if skip_broad and i*3>prior and k==['ZZZ']:deferred.append((i,prior))
            else:jobs.append(([(i,prior)],maxn))
    else:jobs=[([(j,64)],maxn) for j in range(64)]
    from multiprocessing import Pool
    with Pool(workers,maxtasksperchild=8) as pool:parts=pool.map(part,jobs,chunksize=1)
    exc.extend(x for a,_ in parts for x in a);kept=sorted(x for _,q in parts for x in q)
    verify_partition(exc+deferred+[(i,maxn) for i,k in kept])
    save(OUT/f'parquet-c6-square-stations-{maxn}.json.gz',dict(maximum=maxn,excluded=sorted(exc),kept=kept,deferred=deferred))
    print(len(kept),kept[:15],kept[-10:])
if __name__=='__main__':
    import sys
    run(*map(int,sys.argv[1:]))
