"""Measure growth costs across the 380 (vertex count, pentagon count) strata.

One sample per 32 groups or part thereof. Each sampled inventory has
expansion weight N/n within its own stratum. No earlier map, time, or
verdict participates in selection. Each search compiles only its own
angular rules and estimates work from uniform samples of its frontier.
"""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory
from time import monotonic, process_time

from estimate_inventory_cost import growth, trial

def draw(stride=32, seed='z-timing-strata-1'):
    cells=defaultdict(list)
    for v,(t,r,a,z,p) in growth.g.inventories():
        if z==2:
            cells[v,p].append((v,p,t,r,a+z))
    sample=[]
    for key,groups in sorted(cells.items()):
        n=(len(groups)+stride-1)//stride
        priority=lambda g:hashlib.sha256(f'{seed} {g}'.encode('ascii')).digest()
        for group in sorted(groups,key=priority)[:n]:
            sample.append(dict(group=list(group),id='g'+'-'.join(map(str,group)),
                               N=len(groups),n=n))
    assert (len(cells),sum(map(len,cells.values())))==(380,59116)
    # Distribute easier and slower strata throughout the work queue.
    return sorted(sample,key=lambda r:hashlib.sha256(r['id'].encode('ascii')).digest())

def measure(item):
    row,out,worker,width,reps,seed=item
    start=process_time()
    jobs,empty,count=growth.tables(row['group'],out)
    data=dict(**row,active_histograms=len(jobs),empty_histograms=len(empty),collars=count)
    if not jobs:
        return dict(**data,roots=0,samples=[],mean_nodes=0,mean_cpu=0,
                    prepare_cpu=process_time()-start)
    if len(jobs)>64:
        raise ValueError('multiple batches')
    with TemporaryDirectory(dir=out) as work:
        path=Path(work)/(row['id']+'.in')
        _,roots=growth.g.write_table(path,jobs,128,128)
        setup=process_time()-start
        _,samples=trial((path,worker,width,0,reps,seed))
    return dict(**data,roots=len(roots),samples=samples,
                mean_nodes=mean(s['nodes'] for s in samples),
                mean_cpu=mean(s['projected_cpu'] for s in samples),prepare_cpu=setup)

def run(a):
    src=json.loads(a.plan.read_text()) if a.plan else draw(a.stride)
    a.out.mkdir(parents=True,exist_ok=True)
    config=dict(plan=src,width=a.width,reps=a.reps,seed=a.seed)
    manifest=a.out/'plan.json'
    if manifest.exists() and json.loads(manifest.read_text())!=config:
        raise ValueError('different timing plan')
    growth.save(manifest,config)
    t=monotonic()
    results=a.out/'timings.jsonl'
    complete={r['id']:r for r in map(json.loads,results.read_text().splitlines())} if results.exists() else {}
    if not complete.keys() <= {r['id'] for r in src}:
        raise ValueError('wrong inventory selection')
    tasks=[(r,a.out,a.worker.resolve(),a.width,a.reps,a.seed) for r in src if r['id'] not in complete]
    with ProcessPoolExecutor(max_workers=a.workers) as pool, results.open('a') as stream:
        for f in as_completed(pool.submit(measure,task) for task in tasks):
            row=f.result()
            complete[row['id']]=row
            print(json.dumps(row,separators=(',',':')),file=stream,flush=True)
            if len(complete)%25==0 or len(complete)==len(src):
                print('timed',len(complete),'of',len(src),'elapsed',round(monotonic()-t,1),
                      'largest node estimate',format(max(r['mean_nodes'] for r in complete.values()),'.4g'),flush=True)
    if len(complete)!=len(src):raise ValueError('incomplete survey')

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--worker',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=32)
    parser.add_argument('--stride',type=int,default=32)
    parser.add_argument('--plan',type=Path,help='revisit a previously chosen subset')
    parser.add_argument('--width',type=int,default=4096)
    parser.add_argument('--reps',type=int,default=6)
    parser.add_argument('--seed',default='growth-strata-v1')
    run(parser.parse_args())
