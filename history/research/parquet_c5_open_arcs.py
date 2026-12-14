"""Extend the 42 pentagonal rings with a trivalent anchor and free base folds.

Compare a *physical* second marking against its whole angular catalogue while
building the exterior. A forced re-root at another, lower-valent pentagon is
recorded separately, to be reconciled against that branch's final catalogue.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from flint import ctx

from parquet_c5_anchored import ROOT,OUT,WORDS,covered,certify_realization,code
from parquet_c5_anchored_five import prep,BELTS
from parquet_c5_anchored_five_growth import seed,valid,pivot
from parquet_rim10_search_topology import Invalid
from parquet_sixty_43343_interval import IntervalSurface
from parquet_z_3344_paired_anchors import load,save
from parquet_z_4444_reroot_pilot import exterior
from parquet_z_trivalent import FACE,reflect
from parquet_z_trivalent_totals import read
from parquet_trivalent_survey import move_pattern
from parquet_c5_witnesses import BASE

@cache
def oriented_rings(kind):
    if kind=='Q932':
        r=tuple(map(tuple,load(OUT/'parquet-c5-quad.json.gz')['rows'][931]['ring']))
        return tuple(sorted({move_pattern(r,j,d) for j in range(5) for d in (-1,1)}))
    if kind=='Z':
        data=read('parquet-z-degree-five-angular.json')
        rows={tuple(map(tuple,r['ring'])) for p in data['patterns'] for r in p['rows']
              if r['status']=='strict' and all(max(v)<=6 for v in r['ring'])}
        return tuple(sorted(rows|{reflect(r) for r in rows}))
    a=load(OUT/'parquet-c5-anchored-belts.json')['belts']
    b=[r['ring'] for r in load(OUT/'parquet-c5-quad.json.gz')['rows'] if r.get('layers')]
    c=[r for rows in load(BELTS)['groups'].values() for r in rows]
    d=[r['ring'] for r in load(OUT/'parquet-c5-five-angular.json.gz') if r['status']=='strict']
    x={tuple(map(tuple,r)) for r in a+b+c+d}
    return tuple(sorted({move_pattern(r,i,s) for r in x for i in range(5) for s in (-1,1)}))

@cache
def cyclic(w):
    return min(w[i:]+w[:i] for i in range(len(w)))

@cache
def at_corner(kind,index,pre,suf,closed,whole):
    seedword=FACE if kind=='Z' else BASE
    answer=0
    for j,r in enumerate(oriented_rings(kind)):
        f=r[index]
        if (len(pre)+len(suf)>len(f) or (closed and len(pre)!=len(f))
            or f[:len(pre)]!=pre or (suf and f[-len(suf):]!=suf)):
            continue
        if whole and cyclic((seedword[index],)+f)!=whole:
            continue
        answer|=1<<j
    return answer

def transfer(s,r):
    fs=s.facets;old=fs[0].ring
    targets={v:cyclic((5,)+r[j]) for j,v in enumerate(old)}
    following=defaultdict(dict);preceding=defaultdict(dict);sectors=defaultdict(list)
    opens={v for e in s.starts for v in e}
    for f in fs:
        for j,v in enumerate(f.ring):
            p,q=f.ring[j-1],f.ring[(j+1)%len(f.ring)]
            following[v][p]=q,f.word[j]
            preceding[v][q]=p,f.word[j]
            sectors[v].append(f.word[j])
    # Here a complete environment of four known 60-degree sectors and a
    # pentagon is particularly restrictive at a neighboring acute Z corner.
    def maxdegree(v):
        if v in targets:return len(targets[v])
        w=sectors[v]
        if v not in opens:return len(w)
        # Integer angle units of 6 degrees.
        units={3:10,4:15,5:18,6:20}
        return len(w)+(59-sum(units[k] for k in w))//10
    def mindegree(v):
        if v in targets:return len(targets[v])
        return max(3,len(sectors[v]))
    for f in fs[1:]:
        w=f.word;vs=f.ring
        if w==BASE:
            if all(maxdegree(v)<5 for v in vs):
                possible=-1
                for j,v in enumerate(vs):
                    ext=exterior(v,vs[j-1],vs[(j+1)%5],following,preceding)
                    possible &= at_corner('Q932',j,*ext,targets.get(v,()))
                if not possible or any(maxdegree(v)<4 for v in vs):
                    return 'other_low_pentagon'
            kind='P'
        elif len(w)==4 and 3 in w and 6 in w and any(w[j-1]==v for j,v in enumerate(w)):
            start=next(j for j in range(4) if w[j:]+w[:j]==FACE)
            vs=vs[start:]+vs[:start]
            if all(maxdegree(v)<5 for v in vs) and any(maxdegree(v)<4 for v in vs):
                return 'archive'
            if not (any(mindegree(v)>4 for v in vs) or any(maxdegree(v)<4 for v in vs)):
                continue  # A four-at-every-corner Z could survive.
            kind='Z'
        else:continue
        options=-1
        for j,v in enumerate(vs):
            ext=exterior(v,vs[j-1],vs[(j+1)%len(vs)],following,preceding)
            options &= at_corner(kind,j,*ext,targets.get(v,()))
            if not options:return 'archive_or_impossible' if kind=='Z' else 'other_pentagon_impossible'
    return None


def work(task):
    i,r,limit,reverse=task
    root=ROOT/f'arc-final-{i}-{int(reverse)}.json.gz'
    r=tuple(map(tuple,r))
    with ctx.workprec(192):
        e=prep(r)
        stack=[seed()];stats=Counter();models={};free=[]
        while stack and stats['visited']<limit:
            fs=stack.pop();stats['visited']+=1
            try:s=IntervalSurface(fs)
            except Invalid:stats['invalid']+=1;continue
            if not valid(s,r):stats['other_star']+=1;continue
            tag=transfer(s,r)
            if tag:
                stats[tag]+=1;continue
            if not s.starts:
                faces=[(f.ring,f.word) for f in fs];key=code(faces)
                if key not in models:
                    metric=certify_realization(fs)
                    assert metric['status'] in ('realized','infeasible')
                    models[key]=dict(**metric,faces=faces)
                stats['closed']+=1;continue
            p=pivot(s,r,e,reverse)
            if p is None:
                stats['free']+=1;free.append([(f.ring,f.word) for f in fs]);continue
            if not p[1]:stats['empty']+=1
            stack.extend(s.advance(p[0],z) for z in p[1])
        stats['pending']=len(stack)
    result=dict(id=i,stats=stats,models=models,free=free,limit=limit)
    save(root,result)
    return i,dict(stats)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--workers',type=int,default=3)
    ap.add_argument('--limit',type=int,default=1500)
    ap.add_argument('--reverse',action='store_true')
    ap.add_argument('--belts',nargs='*',type=int)
    a=ap.parse_args()
    rows=load(BELTS)['groups']['strict_free']
    jobs=[(i,r,a.limit,a.reverse) for i,r in enumerate(rows,1) if not a.belts or i in a.belts]
    with ProcessPoolExecutor(a.workers) as pool:
        for i,res in pool.map(work,jobs):print(i,res,flush=True)
