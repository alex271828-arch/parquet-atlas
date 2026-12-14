"""Couple the exposed rim of the 42 anchored continuous belts to its free folds."""
from fractions import Fraction
from functools import cache
from itertools import product
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from flint import arb,ctx

from parquet_c5_five import ends,image,compare,minimum,maximum,rat,endpoint_box,reverse
from parquet_c5_five_rims import tip_hinges,cyclic_choices
from parquet_c5_anchored import BUDGET,OUT,WORDS,LABELS,load,save
from parquet_c5_anchored_five import routes,route_val,BELTS
from parquet_hp_outer import spokes
from parquet_mixed_chains import tri_cos

T=(3,)*3
def stations(r):
    entries=[]
    for i,f in enumerate(r):
        for k in f[1:-1]:entries.append((False,BUDGET.corner_words(k)))
        entries.append((True,BUDGET.edge_words(f[-1],r[(i+1)%len(r)][0])))
    n=len(entries); keys=[i for i,(edge,w) in enumerate(entries) if not edge]
    out=[]
    for i,j in zip(keys,keys[1:]+[keys[0]+n]):
        row=[]
        for ww in product(*(entries[k%n][1] for k in range(i,j+1))):
            active=[k for k in range(i,j+1) if not entries[k%n][0] or ww[k-i]!=T]
            p=[]
            for l,h in zip(active,active[1:]):
                a,b=ww[l-i],ww[h-i]
                m=tuple(a[-2:2:-1]) if entries[l%n][0] else a[2:-1]
                p.extend(((x,),()) for x in m)
                u=a[2] if entries[l%n][0] else a[-1]
                v=b[-1] if entries[h%n][0] else b[1]
                p.append(((u,)+(3,)*(h-l-1)+(v,),tuple(k%n for k in range(l+1,h+1))))
            row.append((ww[0],ww[1:-1],ww[-1],tuple(p)))
        out.append(row)
    return out

def qball(q):
    return arb(q.numerator)/q.denominator

def pair(l,h):
    return qball(l).union(qball(h))

def outward(x,bits):
    scale=2**bits
    return Fraction(int((x.lower()*scale).floor().unique_fmpz()),scale),Fraction(int((x.upper()*scale).ceil().unique_fmpz()),scale)

@cache
def bounds(f,l,h):
    s=(5,f);u,v=ends(s)
    a,b=maximum(rat(l),u),minimum(rat(h),v)
    if compare(a,b)>0:return
    return endpoint_box(image(s,b,False),22)[0],endpoint_box(image(s,a,True),22)[1]

def tighten(r,box):
    box=list(box)
    for _ in range(3):
        old=box[:]
        for i,f in enumerate(r):
            if len(f)==2:continue
            j=(i-1)%5
            for a,b,s in ((j,i,f),(i,j,f[::-1])):
                p=bounds(s,*box[a])
                if p is None:return
                l=max(box[b][0],p[0]); h=min(box[b][1],p[1])
                if l>h:return
                box[b]=(l,h)
        if old==box:break
    return box

def survey(job, accept_words=None):
    i,r,depth=job;r=tuple(map(tuple,r))
    with ctx.workprec(160):
        rows=stations(r)
        fixed={j:route_val(path)[0] for j,path in routes(r).items()}
        variables=[j for j,f in enumerate(r) if len(f)==4 and j not in fixed]
        assert variables
        full=[outward(fixed[j],24) if j in fixed else (Fraction(-1),Fraction(1)) for j in range(5)]
        stack=[(full,0,())];cnt=Counter();unresolved=[]
        while stack:
            box,d,address=stack.pop()
            box=tighten(r,box);cnt['tested']+=1
            if box is None:cnt['angular']+=1;continue
            fs=[fixed[j] if j in fixed else pair(*box[j]) for j in range(5)]
            hs=[]
            for j,f in enumerate(r):
                l,h=fs[j-1],fs[j]
                s=(tri_cos(*f,5,False),) if len(f)==2 else (spokes(5,f,l,h) if len(f)==3 else tip_hinges(l,h))
                if s is None:break
                hs.extend(s)
            else:
                if cyclic_choices(rows,((0,1),),hs,WORDS,LABELS,{w[:2] for w in WORDS},False,
                                  accept_words=accept_words):
                    if d==depth:unresolved.append(address);continue
                    v=variables[d%len(variables)];lo,hi=box[v];m=(lo+hi)/2
                    for k,seg in enumerate(((lo,m),(m,hi))):
                        child=box[:];child[v]=seg
                        stack.append((child,d+1,address+(k,)))
                    continue
            cnt['rim']+=1
        ans=dict(id=i,dimension=len(variables),depth=depth,visited=cnt,open=unresolved)
        if accept_words is not None:
            return ans
        path=OUT.parent/'tmp'/f'parquet-c5-arc-rims-{depth}';path.mkdir(exist_ok=True)
        save(path/f'{i}.json.gz',ans)
        return ans

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--depth',type=int,default=6)
    ap.add_argument('--workers',type=int,default=3)
    ap.add_argument('--belts',nargs='*',type=int)
    a=ap.parse_args()
    rings=load(BELTS)['groups']['strict_free']
    with ProcessPoolExecutor(a.workers) as pool:
        rows=list(pool.map(survey,[(i,r,a.depth) for i,r in enumerate(rings,1) if not a.belts or i in a.belts]))
    if not a.belts:save(OUT/f'parquet-c5-arc-rims-{a.depth}.json.gz',rows)
    print('unexcluded',[(s['id'],len(s['open'])) for s in rows if s['open']],flush=True)
