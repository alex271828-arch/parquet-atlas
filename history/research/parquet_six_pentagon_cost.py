"""Estimate the node cost of finishing the separate-inventory six-P census.

Each round is stratified by vertex count. It samples uniformly from the
remaining inventories of every order. At each depth a native reservoir
samples at most width prefixes from the children of the previous sample.
Each step uses its inverse inclusion probability. The resulting estimate
of total nodes is unbiased under uniform sampling. Independent round
estimates X_i give the one-sided 95% lower bound (product X_i / 20)^(1/k)
by Markov's inequality. The bound concerns this code's node count.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from math import exp, log
from pathlib import Path
import json
import random
import statistics
import subprocess
import time

from parquet_six_pentagon_fill import (PROFILES, bounded_profile, domains_from_record,
                                      hinge_table, write_domain, store)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--orders',nargs='+',type=int,default=list(range(25,43)))
    parser.add_argument('--rounds',type=int,default=10)
    parser.add_argument('--per-order',type=int,default=2)
    parser.add_argument('--width',type=int,default=48)
    parser.add_argument('--trials',type=int,default=5)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--seed',type=int,default=63384271)
    args=parser.parse_args()
    if min(args.rounds,args.per_order,args.width,args.trials,args.workers)<1:
        parser.error('sample dimensions must be positive')
    if not set(args.orders)<=set(range(21,43)) or len(set(args.orders))!=len(args.orders):
        parser.error('need distinct orders in 21..42')
    work=args.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    cpp=Path(__file__).with_name('parquet_six_pentagon_fill.cpp')
    binary=work/'sample'
    subprocess.run(['c++','-O3','-std=c++17',str(cpp),'-o',str(binary)],check=True)
    profiles={r['vertices']:r for r in json.loads((PROFILES/'p6-projected-all-orders.json').read_text())}
    for n in args.orders:
        path=PROFILES/('p6-profile-domains21-23.json' if n<=23 else f'p6-profile-domains{n}.json')
        if path.is_file():
            profiles[n]=next(r for r in json.loads(path.read_text()) if r['vertices']==n)
    rng=random.Random(args.seed)
    counts={}
    hinges=hinge_table()
    jobs=[]
    for n in args.orders:
        rec=bounded_profile(profiles[n])
        inventories=sorted({tuple(t) for root in rec['root_face_inventories'] for t in root['TRAZ']})
        counts[n]=len(inventories)
        chosen=set()
        for rep in range(args.rounds):
            for inv in rng.sample(inventories,min(len(inventories),args.per_order)):
                jobs.append((rep,n,inv,rng.getrandbits(63)))
                chosen.add(inv)
        if chosen:
            for inv,zrows,prows,stars in domains_from_record(rec,chosen):
                tag=str(n)+'-'+'-'.join(map(str,inv[:4]))
                write_domain(work/(tag+'.domain'),zrows,prows,hinges,stars)
                (work/(tag+'.in')).write_text(' '.join(map(str,(n,*inv,0)))+'\n')

    def measure(job):
        rep,n,inv,seed=job
        tag=str(n)+'-'+'-'.join(map(str,inv))
        output=subprocess.check_output([str(binary),str(work/(tag+'.domain')),str(work/(tag+'.in')),
               '0','/dev/null',str(args.trials),str(args.width),str(seed)],text=True)
        values=[line.split() for line in output.splitlines()]
        if len(values)!=args.trials:raise ValueError('Incomplete sample')
        return dict(round=rep,n=n,TRAZ=inv,seed=seed,
                    estimates=[float(v[1]) for v in values],measured=sum(int(v[2]) for v in values))

    start=time.monotonic()
    with ThreadPoolExecutor(args.workers) as pool:
        samples=list(pool.map(measure,jobs))
    grouped=defaultdict(list)
    for r in samples:
        grouped[r['n'],r['round']].append(statistics.mean(r['estimates']))
    by_order={n:[counts[n]*statistics.mean(grouped[n,i]) if counts[n] else 0
                 for i in range(args.rounds)] for n in args.orders}
    estimates=list(map(sum,zip(*by_order.values())))
    lower=exp((sum(map(log,estimates))-log(20))/args.rounds) if all(estimates) else 0
    summary=dict(inventories=counts,sampled_nodes=sum(r['measured'] for r in samples),seed=args.seed,
                 per_order=args.per_order,width=args.width,trials=args.trials,rounds=args.rounds,
                 estimated_nodes_per_round=estimates,mean_estimated_nodes=statistics.mean(estimates),
                 lower_95_nodes=lower,sample_seconds=round(time.monotonic()-start,3),
                 by_order=by_order)
    store(work/'cost.json',summary|{'samples':samples})
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
