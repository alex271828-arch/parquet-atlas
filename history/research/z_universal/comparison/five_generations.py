"""Follow representative surviving jobs from an offline queue replay.

Each generation gives a screened fragment one fixed-size DFS slice. Its
donated continuations are filtered exactly once before entering the next
generation. Sample uniformly among the survivors, never among rejected
jobs. Each sample record represents the same number of original jobs at
its generation. The elapsed-time model uses measured thread CPU only.
"""
import argparse
from collections import Counter
import csv
import json
import os
from pathlib import Path
import random
import subprocess
from statistics import mean, stdev

def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def summary(rows, population, stage):
    n=len(rows)
    times=[sum(int(r[k]) for k in ['filter_us','search_us','children_us'])*1e-6 for r in rows]
    offspring=[int(r['child_survivors']) for r in rows]
    assert min(offspring)>=0
    return dict(stage=stage,sampled=n,active=sum(x>0 for x in offspring),filtered_out=sum(r['status']=='rejected' for r in rows),
                population=population,mean_cpu=mean(times),ideal_days=mean(times)*population/32/86400,
                offspring=sum(offspring),mean_offspring=mean(offspring),largest_family=max(offspring),
                se_offspring=stdev(offspring)/n**.5 if n>1 else None,next_population=population*mean(offspring))

def run(a):
    base=a.base
    def execute(inp,label):
        dest=base/(label+'.children')
        output=base/(label+'.csv')
        with output.open('x') as f:
            subprocess.run([a.worker.resolve(),inp,str(a.limit),str(a.workers)],
                           env=dict(os.environ,FIVE_CHILDREN=str(dest)),stdout=f,check=True)
        rows=load(output)
        assert len(rows)==len(set(r['id'] for r in rows))==len(inp.read_text().splitlines())
        children={}
        with dest.open() as f:
            for line in f:
                parent,index,marking,data=line.split()
                key=(parent,int(index))
                assert key not in children
                children[key]=f'2 {marking} 0 {data}'
        assert Counter(x[0] for x in children)==Counter({r['id']:int(r['child_survivors']) for r in rows})
        return rows,children
    initial=load(base/'sample.csv')
    manifest=json.loads((base/'jobs.json').read_text())
    assert len(initial)==manifest['sample']
    stats=[summary(initial,manifest['population'],0)]
    print(stats[-1],flush=True)
    # Replay only the original slices with surviving children to recover
    # their exact states. The population estimates use the first pass once.
    saved={r['id']:r for r in initial if int(r['child_survivors'])}
    cut=base/'again.txt'
    with cut.open('x') as f:
        for line in (base/'jobs.txt').read_text().splitlines():
            if line.split()[0] in saved:
                print(line,file=f)
    rows,pool=execute(cut,'again')
    for r in rows:
        assert all(saved[r['id']][k]==v for k,v in r.items() if not k.endswith('_us'))
    rng=random.Random(a.seed)
    for j in range(1,a.stages+1):
        if not pool:break
        keys=rng.sample(sorted(pool),min(a.size,len(pool)))
        name=f'round{j}'
        inp=base/(name+'.txt')
        with inp.open('x') as f:
            for i,k in enumerate(keys):
                print(i+1,pool[k],file=f)
        rows,pool=execute(inp,name)
        stats.append(summary(rows,stats[-1]['next_population'],j))
        print(stats[-1],flush=True)
        (base/'generations.json').write_text(json.dumps(dict(
            seed=a.seed,limit=a.limit,size=a.size,stages=stats,
            total_ideal_days=sum(r['ideal_days'] for r in stats),
            caution='A simulation using fixed node counts and sampling at each generation. No verdict on unexplored branches.'),indent=2)+'\n')
        if sum(r['ideal_days'] for r in stats)>500: break

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base',type=Path,default=Path('.'))
    p.add_argument('--worker',type=Path,required=True)
    p.add_argument('--size',type=int,default=384)
    p.add_argument('--limit',type=int,default=15104)
    p.add_argument('--workers',type=int,default=32)
    p.add_argument('--stages',type=int,default=5)
    p.add_argument('--seed',type=int,default=20261212)
    run(p.parse_args())
