"""Exhaust the possible first-layer anchors on the eight quadrivalent spokes.

Only the one-five-link branch has one free seed fold. A trivalent vertex at
the far end of any quadrivalent spoke fixes its dihedral and an adjacent
base fold. Propagating through the quadrivalent chain pins the whole ring.
Every possible anchor is tested, including folds at algebraic equalities.
"""
from collections import Counter
from functools import cache
from fractions import Fraction
from itertools import product
from flint import ctx
from parquet_c5_five_rims import *
from parquet_c5_five import compare,tip,ends
from parquet_sixty_44444_belts import exact
from parquet_layer_links import fold_id
from parquet_hp_outer import ball
from parquet_mixed_chains import tri_cos,REAL

@cache
def presets():
    opts={}
    for a,b,c in product(LABELS,repeat=3):
        if 2*(a*b+b*c+a*c)<=a*b*c:continue
        x=tri_cos(a,b,c,True)
        if REAL.lt(-1,x) and REAL.lt(x,1):
            opts.setdefault(fold_id(x),(x,(a,b,c)))
    return list(opts.values())

@cache
def fixed(f,side):
    ca,sa=trig(f[0],True);cm,sm=trig(f[1],True);cb,sb=trig(f[-1],True)
    if side:ca,cb,sa,sb=cb,ca,sb,sa
    cf,sf=trig(5,True)
    return [((h*sa*sm+ca*cm-cf*cb)/(sf*sb),lab) for h,lab in presets()]

def cmp(a,x):
    h=interval(a);v=ball(x)
    if h<v:return -1
    if h>v:return 1
    return REAL.cmp(exact(a),x)

def inverse(path,lo,hi,x):
    increasing=len(path)%2==0
    def s(q):return cmp(trace(path,rat(q))[-1],x)*(1 if increasing else -1)
    if s(lo)>0 or s(hi)<0:return
    if path:
        dl,dh=domain(path)
        for boundary in (dl,dh):
            if cmp(trace(path,boundary)[-1],x)==0:return
    for _ in range(40):
        m=(lo+hi)/2;v=s(m)
        if v==0:return m,m
        if v<0:lo=m
        else:hi=m
    return lo,hi

@cache
def short_stars(labels,hpos,fold):
    # The enclosing length-three vertex must also have the correct fold
    # on its possible second spoke. The projected 60/90/... choices here
    # are the angles at the outer end, independent of the basal station.
    a,b=labels[hpos:hpos+2]
    opts=(labels[(hpos+2)%3],) if len(labels)==3 else LABELS
    result=[]
    for c in opts:
        if 2*(a*b+b*c+a*c)<=a*b*c:continue
        q=tri_cos(a,b,c,True)
        if fold_id(q)!=fold:continue
        if len(labels)==2:return (None,)
        t=1-hpos
        result.append(ball(tri_cos(labels[t],labels[t+1],labels[(t+2)%3],True)))
    return tuple(result)

def at_spoke(stations,hs,mark,fold):
    def ok(p):
        for w,k in p:
            if mark not in k:continue
            if len(w)>3:return False
            hpos=k.index(mark)
            options=short_stars(w,hpos,fold)
            if not options:return False
            if len(w)==3 and not any(v.overlaps(hs[k[1-hpos]]) for v in options):return False
        return True
    return [[(b,e,c,p) for b,e,c,p in station if ok(p)] for station in stations]

def check(job):
    i,r,row=job
    with ctx.workprec(160):
        j=r.index(V);r=r[j:]+r[:j]
        b=Belt(r);l,h=b.domain[0]
        kept=[];stats=Counter()
        if row['open_cells']:
            intervals=[]
            for (a,) in row['open_cells']:
                k,n=a;intervals.append((l+(h-l)*Fraction(k,n),l+(h-l)*Fraction(k+1,n)))
            path=b.chain[0]
            for q,f in enumerate(r[1:],1):
                for side in (0,1):
                    prefix=path[:q-side]
                    for x,lab in fixed(f,side):
                        stats['anchors']+=1
                        if not any(cmp(trace(prefix,rat(a))[-1],x)*cmp(trace(prefix,rat(v))[-1],x)<=0
                                   for a,v in intervals):continue
                        xs=inverse(prefix,l,h,x)
                        if xs is None:continue
                        lo,hi=xs
                        hs=b.hinges(((0,1),),(lo,hi))
                        if hs is None:continue
                        stats['angular_candidates']+=1
                        mark=3+(q-1)*2+side
                        hq=fold_id(tri_cos(*lab,True))
                        station_rows=at_spoke(b.stations,hs,mark,hq)
                        layers=cyclic_choices(station_rows,((0,1),),hs,WORDS,LABELS,ADJACENT,True)
                        if layers:
                            kept.append(dict(corner=q,side=side,outer_star=lab,parameter=list(map(str,xs)),layers=layers))
        return dict(number=i,ring=r,statistics=stats,anchors=kept)

def run(workers):
    from multiprocessing import Pool
    rows=load(OUT/'parquet-c5-five-rims-coupled-8.json.gz')
    jobs=[(i,r,d) for i,(r,d) in enumerate(zip(data(),rows),1) if r.count(V)==1]
    with Pool(workers,maxtasksperchild=30) as p:
        res=list(p.imap_unordered(check,jobs,chunksize=1))
    res.sort(key=lambda o:o['number'])
    save(OUT/'parquet-c5-five-rim-anchors.json.gz',res)
    print('belts, anchored overlaps:',len(res),sum(bool(v['anchors']) for v in res),sum(len(v['anchors']) for v in res))
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
