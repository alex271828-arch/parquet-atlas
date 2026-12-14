"""Split an individual parent by strip counts. Identical join and acceptance tests."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time
import saturate as s
from general_disks import local,bound
from general_join import decorate


def parts(task):
    v,shard,fs,turn,caps=task
    opt=[]
    for fan in local(v,fs,turn,caps,keep_p=s.KEEP_P,shard=shard):
        try:
            item=decorate(v,turn,fan,s.ALLOWED)
        except ValueError:
            continue
        if item is not None: opt.append(item)
    return v,opt


def run(args):
    t=time.monotonic()
    allowed=s.allowed_from_table(args.table)
    s.setup(allowed,args.keep_p)
    fs,=[r['faces'] for r in s.rows(args.sources) if s.tag(r['faces'])==args.parent]
    turns={}
    for i,(vs,w) in enumerate(fs):
        for j,v in enumerate(vs):
            turns.setdefault(v,{})[vs[(j+1)%len(vs)]]=(i,w[j],vs[j-1])
    caps={v:bound([a for _,a,_ in turn.values()],args.keep_p) for v,turn in turns.items()}
    jobs=[(v,(i,args.workers),fs,turn,caps) for i in range(args.workers) for v,turn in turns.items()]
    options={v:[] for v in turns}
    with ProcessPoolExecutor(args.workers,initializer=s.setup,initargs=(allowed,args.keep_p)) as pool:
        for i,(v,opt) in enumerate(pool.map(parts,jobs),1):
            options[v].extend(opt)
            if i%16==0 or i==len(jobs):
                print(i,len(jobs),[len(w) for w in options.values()],time.monotonic()-t,flush=True)
    r=s.children((args.parent,fs,args.seconds),options=options)
    r['elapsed']=time.monotonic()-t
    path=args.work/'keep-p' if args.keep_p else args.work
    path.mkdir(exist_ok=True,parents=True)
    dest=path/(args.parent+'.json')
    if not r['complete'] and dest.exists():
        prior=json.loads(dest.read_text())
        s.check(not prior['complete'])
        r['next']={**prior['next'],**r['next']}
    s.save(dest,r)
    print(r['counts'],r['complete'],len(r['next']),r['elapsed'])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('parent')
    p.add_argument('--sources',type=Path,default=s.ROOT/'seeds/screened.jsonl')
    p.add_argument('--table',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--workers',type=int,default=32)
    p.add_argument('--seconds',type=float,default=0)
    p.add_argument('--keep-p',action='store_true')
    run(p.parse_args())
