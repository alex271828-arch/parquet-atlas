"""Interval test of every frontier trapezoid using the curvature of its outer rim.

The ring around each of its four corners is fixed. For every outward
parameter box in the registered frontier, require admissible full stars
around the exposed rim. Further identifications of rim vertices preserve
the consecutive sectors at each occurrence and need not be guessed.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from multiprocessing import get_context
import json
from pathlib import Path

from flint import ctx
from parquet_six_pentagon_high_balance import ROOT, LABEL
from parquet_six_pentagon_high_collars import solve
from parquet_host_frontier import dependencies
from parquet_small_z_five_growth import hinges,stations
from parquet_small_z_new_second import describe
from parquet_small_z_second_collar import WS
from parquet_small_z_4455_search import read
from parquet_small_z_4444_batch_rims import covers
from pp60_exhaust.flowers_archive import FINISH
from pp60_exhaust import flowers_metric as metric
from pp60_exhaust.collar_csp import rot

OUTPUT=ROOT/'output'


def bits(mask):
    while mask:
        v=mask&-mask
        yield v.bit_length()-1
        mask-=v


def work(job):
    k,ring,words,mesh,depth,links=job
    metric.LINKS=links
    metric.missing.cache_clear()
    ctx.prec=144
    paths=describe(ring,words,WS,stations(ring))
    out={}
    if k.startswith('4444.'):
        cover=covers()[k]
    def pass_box(w,box,left):
        if len(box)==1:
            (j,N),=box
            h=cover.hinges(Fraction(j,N),Fraction(j+1,N))
        else:
            h=hinges(ring,box)
        if not metric.rim_exists(h,paths[w]):return False
        if not left:return True
        dim=min(range(len(box)),key=lambda j:box[j][1])
        i,n=box[dim]
        return any(pass_box(w,box[:dim]+((2*i+s,2*n),)+box[dim+1:],left-1) for s in (0,1))
    for w,m in words.items():
        # Finding one surviving box is enough to keep a word. On an excluded
        # word every set bit is tested, including the continuous boundaries.
        out[w]=None
        for j in bits(m):
            box=((j,1024),) if len(ring[2])==3 else tuple(map(tuple,mesh[j]))
            if pass_box(w,box,depth):
                out[w]=j;break
    return k,out


def perform(n,depth,workers,allowed=None):
    if allowed is None:allowed,_,_=dependencies()
    rows=json.loads((OUTPUT/'parquet-pass-5.json').read_text())['belts']
    kept,hist,stars,_=solve(n,rows,allowed)
    links={tuple(LABEL[q] for q in s) for s in stars}
    front=read(OUTPUT/FINISH)['frontier']
    mesh=read(OUTPUT/'parquet-small-z-new-second.json.gz')['belts']
    census=read(OUTPUT/'parquet-small-z-census.json.gz')['belts']
    jobs=[]
    for k,words in front.items():
        ring=tuple(map(tuple,census[k]['ring']))
        ws={w:m for w,m in words.items() if (ring,w) in kept}
        if ws:jobs.append((k,ring,ws,mesh[k]['boxes'] if k in mesh else None,depth,links))
    outcomes={}
    with ProcessPoolExecutor(workers,mp_context=get_context('fork')) as pool:
        for k,byword in pool.map(work,jobs):
            outcomes[k]=byword
    return dict(n=n,depth=depth,stable_transitions=hist,words_before=len(kept),
                words_after=sum(sum(j is not None for j in ws.values()) for ws in outcomes.values()),
                first_surviving_box=outcomes)


if __name__=='__main__':
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('n',type=int)
    args.add_argument('--depth',type=int,default=0)
    args.add_argument('--workers',type=int,default=2)
    args.add_argument('--output',type=Path)
    a=args.parse_args();report=perform(a.n,a.depth,a.workers)
    if a.output:a.output.write_text(json.dumps(report,indent=2)+'\n')
    print({k:v for k,v in report.items() if k!='first_surviving_box'})
