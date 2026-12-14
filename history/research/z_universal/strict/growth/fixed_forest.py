"""One descent rule on every recorded Z map. Audit only, independent of generation."""
import argparse, gzip, json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from audit_mixed import ARCHIVE
from saturate import ROOT,tag,inventory,rows,check,quotient,edges,as_jsonl
from propagation import variables,compress,lifted_columns,forced
from general_disks import bound


def choose(fs):
    c,z,p=variables(fs)
    bits,sinks,_=compress(c,z,p)
    allowed=set(sinks)-{bits[e] for face in p for e in face}
    if not allowed:return None
    cols=lifted_columns(bits,z,p)
    choices=[]
    for sink in sorted(allowed):
        off=forced(bits,z,cols,sink)
        if any(bits[t] in off for r in p for t in r):continue
        drop={e for e,t in c.items() if bits[t] in off}
        if sum(sum(e not in drop for e in edges(v))>=3 for v,w in fs)>=4:
            choices.append(sorted(drop))
    return min(choices,key=lambda x:(len(x),x),default=None)


def row(data):
    name,fs=data
    branch,d,p,u,n=inventory(fs)
    check(branch!='no_Z')
    result=dict(id=name,key=tag(fs),p=p,u=u,vertices=n,d=d)
    zero=choose(fs)
    if zero:
        y=quotient(fs,set(zero))
        check(y and inventory(y)[2]==p and inventory(y)[4]<n)
        groups={v:v for vs,w in fs for v in vs}
        for a,b in zero:
            x,yv=groups[a],groups[b]
            groups={i:x if q==yv else q for i,q in groups.items()}
        size=max(Counter(groups.values()).values())
        check(size<=6)
        result.update(parent=tag(y),zero=zero,max_copies=size)
    return result


def run(workers):
    with gzip.open(ARCHIVE,'rt') as f: maps=json.load(f)['types']
    no_z={tag(r['faces']) for r in rows(ROOT/'seeds/no-z.jsonl')}
    with ProcessPoolExecutor(workers) as pool:
        records=list(pool.map(row,((k,t['faces']) for k,t in maps.items()),chunksize=12))
    known={r['key']:r for r in records}
    check(len(known)==len(records) and not no_z.intersection(known))
    origins=Counter()
    depth=Counter()
    for r in sorted(records,key=lambda v:v['vertices']):
        if 'parent' not in r:
            root=r['key']
            level=0
        elif r['parent'] in no_z:
            root=r['parent']
            level=1
        else:
            earlier=known[r['parent']]
            root=earlier['root']
            level=earlier['depth']+1
        r.update(depth=level,root=root)
        depth[level]+=1
        origins[root]+=1
    report=dict(scope='Structural descent on recorded Z types. No upper bound.',total=len(records),
                sources=sum('parent' not in r for r in records),
                by_deficit=sorted(Counter(r['d'] for r in records if 'parent' not in r).items()),
                depth=sorted(depth.items()),ending_at_no_z=sum(v for k,v in origins.items() if k in no_z),
                used_no_z=len(no_z.intersection(origins)),fiber=sorted(Counter(r['max_copies'] for r in records if 'parent' in r).items()))
    out=ROOT/'benchmark'
    out.mkdir(exist_ok=True,parents=True)
    (out/'forest.jsonl').write_text(as_jsonl(records))
    text=json.dumps(report,indent=2)+'\n'
    (out/'forest.json').write_text(text)
    print(report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=4)
    run(p.parse_args().workers)
