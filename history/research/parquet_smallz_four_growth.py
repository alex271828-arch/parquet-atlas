"""Grow an ordered second collar on each remaining 4444 trapezoid layer.

An edge carries an oriented *whole* next face, shared by both its endpoints.
Each rim vertex supplies the folds on its two bordering edges. A one-sector
completion must continue the same face to the next edge. A two-sector
completion fixes both folds as functions of the first-layer fold parameter.
Larger fans keep arbitrary folds, subject to their angle budgets. Tests use
closed outer enclosures; coincident ends stay open rather than being discarded.
"""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from itertools import product
from pathlib import Path

from flint import ctx
from parquet_c5_quad import WORDS, LABELS, ADJACENT
from parquet_c6_quad_rims import gap_possible
from parquet_layer_links import dot
from parquet_octagon_33_rim import known_chain, sector_menu
from parquet_z_3344_paired_anchors import load, save
from parquet_z_4444_continuous_cover import RimCover, obligations, rim_pass
from parquet_z_4444_isolated_rim import rim_types
from parquet_z_trivalent_totals import OUT, read

UNITS={3:10,4:15,5:18,6:20}
WORD_ID={w:i for i,w in enumerate(WORDS)}
BYPASS='boundary identification possible'


@cache
def flexible_options(labels, counts):
    room=60-sum(UNITS[n] for n in labels)
    options=set()
    for n in counts:
        if len(labels)+n<3 or 10*n>=room:
            continue
        for a,b in product(LABELS,repeat=2):
            if n==1:
                if a==b and UNITS[a]<room:options.add((a,b,True))
            elif UNITS[a]+UNITS[b]+10*(n-2)<room:
                options.add((a,b,False))
    return sorted(options)


@cache
def pairs(a,b,single):
    return [(i,j) for i,wi in enumerate(WORDS) if wi[1]==a
            for j,wj in enumerate(WORDS) if wj[0]==b
            and (not single or wi[1:]+wi[:1]==wj)]


def menu(vertex,hs):
    labels,ids=vertex
    folds=tuple(hs[i] for i in ids)
    if len(labels)>2:
        rays=known_chain(labels,folds)
        if dot(rays[0],rays[-1]).contains(1):
            return BYPASS
    finite=sector_menu(labels,folds,finite_labels=LABELS)
    if finite is None:
        finite=[]
        sizes=(1,2,3,4)
    else:
        sizes=(3,4)
    options=[(a,None,b,None,single) for a,b,single in flexible_options(labels,sizes)]
    options.extend(finite)
    states=[]
    for a,l,b,r,single in options:
        states.extend((i,l,j,r) for i,j in pairs(a,b,single))
    return states


def consistent(rim,get_menu,support=None):
    menus=[get_menu(vertex) for vertex in rim]
    if any(not a for a in menus):return 'inconsistent'
    if BYPASS in menus:return BYPASS
    start=min(range(len(rim)),key=lambda j:len(menus[j]))
    ordered=menus[start:]+menus[:start]
    by_word=[]
    for row in ordered:
        group=defaultdict(list)
        for state,(left,l,right,r) in enumerate(row):
            group[left].append(state)
        by_word.append(group)
    @cache
    def successors(i,state):
        _,_,word,r=ordered[i][state]
        j=(i+1)%len(ordered)
        hits=[]
        for t in by_word[j][word]:
            l=ordered[j][t][1]
            if l is not None and r is not None and not r.overlaps(l):
                continue
            if support is not None and not support((i+start)%len(ordered),word,l,r):
                continue
            hits.append(t)
        return tuple(hits)
    @cache
    def walk(i,state,initial):
        nxt=successors(i,state)
        if i==len(ordered)-1:
            return initial in nxt
        return any(walk(i+1,t,initial) for t in nxt)
    return 'edge words and folds match' if any(walk(0,t,t) for t in range(len(ordered[0]))) else 'inconsistent'


def work(job):
    spec,rows,start,n=job
    with ctx.workprec(160):
        cover=RimCover(tuple(map(tuple,spec['sectors'])),spec['open_leg_cosine'])
        rims={r['orbit']:tuple(rim_types(*(tuple(map(tuple,r[k])) for k in ('edge_words','corner_words')))) for r in rows}
        grouped=defaultdict(list)
        for r in rows:
            for j in r['bins']:
                grouped[j].append(r['orbit'])
        live=defaultdict(list);stats=Counter()
        stack=[(i,start,active) for i,active in grouped.items()]
        while stack:
            i,k,active=stack.pop()
            hs=cover.hinges(Fraction(i,k),Fraction(i+1,k))
            tests=obligations(hs,words=WORDS,allowed=LABELS,adjacent=ADJACENT,gap_possible=gap_possible)
            @cache
            def get_menu(v):
                return menu(v,hs)
            keep=[]
            for orbit in active:
                rm=rims[orbit]
                if not rim_pass(rm,tests,True):
                    stats['rim vertex/edge/next spoke']+=n//k
                    continue
                verdict=consistent(rm,get_menu)
                if verdict=='inconsistent':
                    stats['no cyclic next-face assignment']+=n//k
                    continue
                if k==n:
                    live[orbit].append(i)
                    stats[verdict]+=1
                else:
                    keep.append(orbit)
            if keep:
                stack.extend(((2*i,2*k,keep),(2*i+1,2*k,keep)))
        out=[dict(r,bins=sorted(live[r['orbit']]),rim=rims[r['orbit']]) for r in rows]
        return dict(belt=spec['belt'],stats=stats,layers=out)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--bins',type=int,default=128)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    if args.bins<128 or args.bins&(args.bins-1):
        p.error('bins must be a power of two >=128')
    root=load(OUT/'parquet-c5-z-roots.json.gz')
    grouped=defaultdict(list)
    for r in root['universal_layers']:grouped[r['belt']].append(r)
    path=OUT.parent/'tmp'/f'parquet-smallz-four-{args.bins}'
    path.mkdir(parents=True,exist_ok=True)
    jobs=[(r,grouped[r['belt']],128,args.bins) for r in root['all_four_angular']
          if r['belt'] in grouped and not (path/f"{r['belt']}.json.gz").exists()]
    with ProcessPoolExecutor(args.workers) as pool:
        for d in pool.map(work,jobs):
            save(path/f"{d['belt']}.json.gz",d)
    results=[load(path/f'{b}.json.gz') for b in sorted(grouped)]
    all_rows=[r for b in results for r in b['layers']]
    kept=[r for r in all_rows if r['bins']]
    out=dict(denominator=args.bins,inputs=len(all_rows),remaining_layers=len(kept),
             remaining_belts=len({r['belt'] for r in kept}),remaining_bins=sum(len(r['bins']) for r in kept),belts=results)
    save(OUT/f'parquet-smallz-4444-growth-{args.bins}.json.gz',out)
    print({k:v for k,v in out.items() if k!='belts'})

if __name__=='__main__':main()
