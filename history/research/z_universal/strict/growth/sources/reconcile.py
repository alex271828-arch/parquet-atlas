"""Verify cone and parent tests on independently determined types. No catalogue input."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
import argparse,json
from pathlib import Path
from early import G
from saturate import rows,inventory,as_jsonl,check,tag,key,ROOT
from seed_boundary import BRANCHES
from cone.criterion import classify
from propagation import inspect

def verdict(f):
    status=classify(f)
    report=inspect(f,keep_p=True)
    check(report['terminal']==(status!='reducible'))
    return status

def reconcile(output,workers,residual=None,expected=None):
    output.mkdir(parents=True,exist_ok=True)
    branches=dict(BRANCHES)
    if residual is not None:branches['residual']=residual
    data={}; counts=Counter(); groups=defaultdict(Counter); sources=[]; actual=set()
    for branch,path in branches.items():
        for row in rows(path):
            f=row['faces']
            name,d,p,u,v=inventory(f)
            check(name==branch)
            code=key(f)
            check(code not in data)
            data[code]=(d,p,u,f,name)
    with ProcessPoolExecutor(workers) as pool:
        for (d,p,u,f,name),status in zip(data.values(),pool.map(verdict,(val[3] for val in data.values()),chunksize=16)):
            counts[status]+=1
            groups[d]['types']+=1
            if status=='reducible':continue
            if name=='residual':actual.add(key(f))
            groups[d]['cores']+=1
            sources.append(dict(d=d,p=p,u=u,proof=status,faces=f))
    if expected is not None:
        check(actual=={key(r['faces']) for r in rows(expected)})
    sources.sort(key=lambda r:(r['d'],key(r['faces'])))
    (output/'cores.jsonl').write_text(as_jsonl(sources))
    (output/'types.jsonl').write_text(as_jsonl(dict(d=d,faces=f) for d,p,u,f,name in sorted(data.values(),key=lambda t:(t[0],key(t[3])))))
    report=dict(branches=list(branches),types=len(data),cores=len(sources),by_deficit=dict(sorted(groups.items())),criterion=counts)
    (output/'totals.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--residual',type=Path,help='types.jsonl from uniform opening')
    p.add_argument('--expected',type=Path,help='derived source list in the residual range')
    reconcile(**vars(p.parse_args()))
