"""Uniform inverse operation on any strictly realizable map on the five-letter alphabet."""
from collect import G,Path,require
from saturate import (tag,as_jsonl,save,rows,allowed_from_table,ROOT,
                      inventory,face_tables,joins,expand,proper,direct_length_test,quotient,edges,minimal)
from elementary import dimension
from fastphase import phase
import argparse,multiprocessing as mp,time,json,signal
from collections import Counter
from folds import run as folds

def alarm(*_):raise TimeoutError()

def children(job, identify=tag):
    k,fs,seconds=job
    t=time.monotonic()
    n=dimension(fs)
    counts=Counter()
    found={}
    signal.signal(signal.SIGALRM,alarm)
    signal.setitimer(signal.ITIMER_REAL,seconds)
    try:
        for choices in joins(fs,allowed,table,keep_p=True):
            if all(g.size==1 for g in choices.values()):continue
            counts['assigned']+=1
            child,off=expand(fs,choices)
            if not any(len(w)==4 and w[0]!=w[2] for _,w in child) or not proper(child):continue
            counts['proper']+=1
            # A positive parent lifts with all edges in off zero. A signed
            # increment positive on off is precisely the condition to open it.
            if not direct_length_test(child,off):continue
            counts['positive']+=1
            if dimension(child)!=n+1:continue
            require(identify(quotient(child,off))==k,'quotient')
            counts['elementary']+=1
            found.setdefault(identify(child),dict(faces=child,zero=sorted(off),d=inventory(child)[1]))
        complete=True
    except TimeoutError:
        complete=False
    finally:signal.setitimer(signal.ITIMER_REAL,0)
    return dict(parent=k,complete=complete,next=found,counts=counts,elapsed=time.monotonic()-t)

def wave(front,work,workers,seconds):
    tasks=[]; results=[]
    for k,f in front.items():
        path=work/(k+'.json')
        if path.exists():
            result=json.loads(path.read_text())
            if result['complete']:
                require(result['parent']==k,'wrong cache key')
                results.append(result)
                continue
        tasks.append((k,f,seconds))
    if tasks:
        print('Expanding',len(tasks),flush=True)
        with mp.get_context('fork').Pool(workers) as pool:
            for i,r in enumerate(pool.imap_unordered(children,tasks),1):
                save(work/(r['parent']+'.json'),r)
                results.append(r)
                if not r['complete'] or i%100==0 or i==len(tasks):
                    print(i,len(tasks),sum(not g['complete'] for g in results),sum(len(g['next']) for g in results),round(time.monotonic()-start,1),flush=True)
    return sorted(results,key=lambda r:r['parent'])

def run(args):
    global allowed,table,start
    start=time.monotonic()
    phase.install()
    allowed=allowed_from_table(args.table)
    table=face_tables(allowed)
    work=args.work
    work.mkdir(exist_ok=True,parents=True)
    out=args.output
    out.mkdir(exist_ok=True,parents=True)
    sources=rows(args.boundary)
    for p in args.inputs:sources+=rows(p)
    front={tag(r['faces']):r['faces'] for r in sources}
    known={k:f for k,f in front.items() if inventory(f)[0]!='no_Z'}
    covered=set(front); manifest=[]; waiting=[]; stats=[]
    for i in range(61):
        results=wave(front,work,args.workers,args.seconds)
        pending={}
        for r in results:
            if not r['complete']:waiting.append(r['parent'])
            manifest.append(dict(parent=r['parent'],complete=r['complete'],proposals=sorted(r['next'])))
            for k,c in r['next'].items():
                if k not in covered:pending.setdefault(k,dict(**c,parent=r['parent']))
        stats.append(dict(parents=len(front),pending=len(pending),unfinished=len(waiting)))
        print(i,stats[-1],flush=True)
        if not pending:break
        covered.update(pending)
        target=out/f'wave{i}'
        target.mkdir(exist_ok=True)
        cases=[c for k,c in sorted(pending.items())]
        freq=Counter(c['d'] for c in cases)
        (target/'pending.jsonl').write_text(as_jsonl(cases))
        (target/'summary.json').write_text(json.dumps(dict(by_deficit={d:dict(pending=n) for d,n in freq.items()})))
        folds(target,args.workers,False)
        front={tag(r['faces']):r['faces'] for r in rows(target/'cores.jsonl')}
        known.update(front)
        stats[-1]['new']=len(front)
        if not front:break
    else:raise RuntimeError('non-increasing opening')
    report=dict(started=len(sources),parents=len(manifest),types=len(known),unfinished=waiting,
                by_d=Counter(inventory(f)[1] for f in known.values()),steps=stats,seconds=time.monotonic()-start)
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    (out/'parents.jsonl').write_text(as_jsonl(manifest))
    (out/'types.jsonl').write_text(as_jsonl(dict(d=inventory(f)[1],faces=f) for k,f in sorted(known.items())))
    print(len(known),len(waiting),round(report['seconds'],2),flush=True)
    require(not waiting,'incomplete expansions')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--table',type=Path,required=True)
    p.add_argument('--boundary',type=Path,default=ROOT/'seeds/no-z.jsonl')
    p.add_argument('--inputs',nargs='*',type=Path,required=True)
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--seconds',type=float,default=0)
    run(p.parse_args())
