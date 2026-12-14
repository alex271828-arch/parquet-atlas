"""Estimate the cost of vertex growth on a reproducible inventory sample.

This estimator samples branches and cannot certify any map verdict. It
uses the same 128-cell angular menus, root convention and child expansion.
Each level's children are sampled uniformly without replacement and
reweighted by the reciprocal inclusion probability, conditional on all
earlier levels. Replicates use distinct seeds. Their dispersion measures
sampling noise within an inventory, not uncertainty across inventories.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean, stdev
import subprocess
from time import monotonic
import scale_growth as growth

def prepare(inputs):
    row,out=inputs
    path=out/(row['id']+'.in')
    jobs,_,_=growth.tables(row['group'],out)
    if not jobs or len(jobs)>64:
        raise ValueError('expected one nonempty batch')
    _,roots=growth.g.write_table(path,jobs,128,128)
    if len(roots)!=row['roots']:
        raise ValueError('root count mismatch')
    return path

def trial(inputs):
    path,worker,width,offset,n,trial_seed=inputs
    seed=int(sha256(f'{trial_seed} {path.stem}'.encode()).hexdigest()[:14],16)+offset
    command=[worker,path,str(width),str(seed),str(n)]
    p=subprocess.run(command,check=True,text=True,stdout=subprocess.PIPE)
    values=[]
    for line in p.stdout.splitlines():
        s,visits,estimate,cpu,seconds,depth,partial=line.split()
        if int(s)!=seed+len(values):
            raise ValueError('incorrect seed')
        values.append(dict(seed=int(s),visited=int(visits),nodes=float(estimate),cpu=float(cpu),
                           projected_cpu=float(seconds),depth=int(depth),sampled_levels=int(partial)))
    if len(values)!=n:raise ValueError('incomplete sample')
    return path.stem,values

def run(a):
    src=json.loads(a.plan.read_text())
    rows=src['samples']
    if a.only:
        rows=[next(r for r in rows if r['id']==key) for key in a.only]
    if len({r['id'] for r in rows})!=len(rows):
        raise ValueError('duplicate group')
    t=monotonic()
    a.out.mkdir(exist_ok=True,parents=True)
    records={r['id']:[] for r in rows}
    with ProcessPoolExecutor(max_workers=min(8,a.workers)) as pool:
        paths=list(pool.map(prepare,[(r,a.out) for r in rows]))
    print('Tables',len(paths),'elapsed',round(monotonic()-t,2),flush=True)
    tasks=[(path,a.worker.resolve(),a.width,i,min(a.chunk,a.reps-i),a.seed)
           for path in paths for i in range(0,a.reps,a.chunk)]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for f in as_completed(pool.submit(trial,job) for job in tasks):
            key,results=f.result()
            values=records[key]
            values.extend(results)
            if len(values)==a.reps:
                values.sort(key=lambda v:v['seed'])
                estimates=[s['nodes'] for s in values]
                average=mean(estimates)
                err=stdev(estimates)/(len(values)**.5*average) if len(values)>1 and average else None
                cpu=mean(r['projected_cpu'] for r in values)
                r=next(r for r in rows if r['id']==key)
                result=dict(id=key,group=r['group'],width=a.width,roots=r['roots'],seed=a.seed,
                            samples=values,mean_nodes=average,relative_se=err,mean_cpu=cpu)
                growth.save(a.out/(key+'.estimate.json'),result)
                print(key,'mean nodes',round(average),'relative se',round(err or 0,4),
                      '32-core seconds',round(cpu/32,2),'elapsed',round(monotonic()-t,2),flush=True)
    if not all(len(v)==a.reps for v in records.values()):raise ValueError('missing trial')
    print('FINISHED',len(rows),flush=True)

if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('plan',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--worker',type=Path,required=True)
    parser.add_argument('--only',nargs='+')
    parser.add_argument('--width',type=int,default=8192)
    parser.add_argument('--workers',type=int,default=32)
    parser.add_argument('--chunk',type=int,default=4)
    parser.add_argument('--reps',type=int,default=16)
    parser.add_argument('--seed',default='growth-estimate-v1')
    run(parser.parse_args())
