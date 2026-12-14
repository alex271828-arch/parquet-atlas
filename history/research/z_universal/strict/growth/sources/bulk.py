"""Stream closed maps through exact length and source tests, retaining those needing folds."""
from collect import *
from fastphase import phase
import multiprocessing as mp
from time import monotonic
from propagation import inspect

def candidate(txt):
    d,f=unpack(txt,WORDS,0,RECT,False)
    code=key(f)
    edges={tuple(sorted((x,v[j-1]))) for v,w in f for j,x in enumerate(v)}
    if not direct_length_test(f,edges):return d,code,0,None
    if not inspect(f,keep_p=True)['terminal']:return d,code,1,None
    return d,code,2,txt

def census(folder,out,mode,lo,hi,workers):
    global WORDS,RECT
    WORDS,roots,stats=json.load((folder/'menu.json').open())
    RECT=mode=='r'
    p=folder/f'0-{len(roots)-1}'
    report=json.loads(p.with_suffix('.stats').read_text())
    require(report['open_roots']==0 and not report['timed_out'],'unfinished growth')
    mask=sum(1<<d for d in range(lo,hi+1))
    logs=[t.split() for t in p.with_suffix('.log').read_text().splitlines()]
    require(len(logs)==len(roots)==report['roots']==report['started_roots'],'coverage')
    require(sum(int(t[2]) for t in logs)==report['closed'] and sum(int(t[1]) for t in logs)==report['nodes'],'log')
    for i,t in enumerate(logs):require([int(t[j]) for j in [0,3,5,6]]==[i,1,mask,0],t)
    out.mkdir(exist_ok=True,parents=True)
    start=monotonic()
    phase.install()
    raw=Counter(); counts=defaultdict(Counter); seen={}; keep={}
    with mp.get_context('fork').Pool(workers) as pool,p.with_suffix('.maps').open() as records:
        for n,(d,code,j,s) in enumerate(pool.imap(candidate,records,chunksize=64),1):
            require(lo<=d<=hi,'deficit')
            raw[d]+=1
            if code in seen:require(seen[code]==j,'repeated map mismatch')
            else:
                seen[code]=j; counts[d][j]+=1
                if s:keep[code]=s
            if n%10000==0:print(n,len(seen),len(keep),round(monotonic()-start,1),flush=True)
    require(sum(raw.values())==report['closed'],'missing records')
    data={}
    with (out/'pending.jsonl').open('w') as f:
        for code,s in sorted(keep.items()):
            d,faces=unpack(s,WORDS,0,RECT,False)
            print(json.dumps(dict(d=d,faces=faces),separators=(',',':')),file=f)
    for d in range(lo,hi+1):
        c=counts[d]
        data[d]=dict(rooted=raw[d],angular=sum(c.values()),positive=c[1]+c[2],parents=c[1],pending=c[2])
    log=dict(growth=report,by_deficit=data,filter_seconds=monotonic()-start)
    print(log,flush=True)
    (out/'summary.json').write_text(json.dumps(log,indent=2)+'\n')
    (out/'roots.log').write_bytes(p.with_suffix('.log').read_bytes())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('mode',choices=['r','z'])
    p.add_argument('lo',type=int)
    p.add_argument('hi',type=int)
    p.add_argument('--workers',type=int,default=4)
    census(**vars(p.parse_args()))
