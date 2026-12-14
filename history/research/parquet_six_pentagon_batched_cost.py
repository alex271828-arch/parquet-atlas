"""Stratified fixed-width sampling of the inventory-batched disk search.

Each order samples batches uniformly from the same Z strata and batches of
at most 64 inventories used by parquet_six_pentagon_batched.py. Independent
round estimates of total nodes give the product-Markov confidence bound used
by parquet_six_pentagon_cost.py. A single sampled batch represents all batches
of that order after weighting. No sample is a completeness certificate.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import random
import statistics
import subprocess
import time
from parquet_six_pentagon_batched import write
from parquet_six_pentagon_fill import bounded_profile,domains_from_record,hinge_table,PROFILES,store


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--orders',type=int,nargs='+',default=list(range(25,43)))
    ap.add_argument('--rounds',type=int,default=8)
    ap.add_argument('--width',type=int,default=32)
    ap.add_argument('--trials',type=int,default=3)
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--per-order',type=int,default=1)
    ap.add_argument('--batch',type=int,default=64)
    ap.add_argument('--seed',type=int,default=829315691)
    a=ap.parse_args()
    if min(a.per_order,a.rounds,a.width,a.trials,a.workers)<1 or not 1<=a.batch<=64:ap.error('invalid sample')
    if len(a.orders)!=len(set(a.orders)) or not set(a.orders)<=set(range(21,43)):ap.error('invalid orders')
    start=time.monotonic()
    rng=random.Random(a.seed)
    work=a.work.resolve();work.mkdir(parents=True,exist_ok=True)
    cpp=Path(__file__).with_name('parquet_six_pentagon_batched.cpp')
    binary=work/'batched'
    subprocess.run(['c++','-O3','-std=c++17',str(cpp),'-o',str(binary)],check=True)
    profiles={r['vertices']:r for r in json.loads((PROFILES/'p6-projected-all-orders.json').read_text())}
    hinges=hinge_table();counts={};jobs=[];inventories={}
    for n in a.orders:
        path=PROFILES/('p6-profile-domains21-23.json' if n<=23 else f'p6-profile-domains{n}.json')
        if path.is_file():profiles[n]=next(r for r in json.loads(path.read_text()) if r['vertices']==n)
        rec=bounded_profile(profiles[n])
        ordered=sorted({tuple(t) for r in rec['root_face_inventories'] for t in r['TRAZ']})
        inventories[n]=len(ordered)
        groups=defaultdict(list)
        for inv in ordered:groups[inv[3]].append(inv)
        batches=[rows[i:i+a.batch] for z,rows in sorted(groups.items()) for i in range(0,len(rows),a.batch)]
        counts[n]=len(batches);chosen=set()
        for rep in range(a.rounds):
            for i in rng.sample(range(len(batches)),min(len(batches),a.per_order)):
                jobs.append((rep,n,i,rng.getrandbits(63)))
                chosen.add(i)
        if chosen:
            selected={t for i in chosen for t in batches[i]}
            domains={d[0][:4]:d for d in domains_from_record(rec,selected)}
            for i in chosen:write(work/f'{n}-{i}.domain',n,[domains[t] for t in batches[i]],hinges)
    def measure(job):
        rep,n,i,seed=job
        output=subprocess.check_output([str(binary),str(work/f'{n}-{i}.domain'),'0','/dev/null',
                                       str(a.trials),str(a.width),str(seed)],text=True)
        values=[v.split() for v in output.splitlines()]
        if len(values)!=a.trials:raise ValueError('incomplete batch sample')
        return dict(round=rep,n=n,batch=i,seed=seed,estimates=[float(v[1]) for v in values],
                    measured=sum(int(v[2]) for v in values))
    prep_seconds=time.monotonic()-start
    with ThreadPoolExecutor(a.workers) as pool:samples=list(pool.map(measure,jobs))
    grouped=defaultdict(list)
    for r in samples:grouped[r['n'],r['round']].append(statistics.mean(r['estimates']))
    by_order={n:[counts[n]*statistics.mean(grouped[n,i]) if counts[n] else 0 for i in range(a.rounds)]
              for n in a.orders}
    estimates=list(map(sum,zip(*by_order.values())))
    lower=math.exp((sum(map(math.log,estimates))-math.log(20))/a.rounds) if all(estimates) else 0
    summary=dict(batch_counts=counts,inventories=inventories,seed=a.seed,sampled_nodes=sum(r['measured'] for r in samples),
                 per_order=a.per_order,width=a.width,trials=a.trials,rounds=a.rounds,batch_size=a.batch,
                 estimated_nodes_per_round=estimates,mean_estimated_nodes=statistics.mean(estimates),
                 lower_95_nodes=lower,elapsed_seconds=time.monotonic()-start,prep_seconds=prep_seconds,by_order=by_order)
    store(work/'cost.json',summary|{'samples':samples})
    print('inventories, groups',sum(inventories.values()),sum(counts.values()),'nodes',summary['sampled_nodes'],
          'mean',summary['mean_estimated_nodes'],'95% lower',lower,'seconds',round(summary['elapsed_seconds'],2))


if __name__=='__main__':main()
