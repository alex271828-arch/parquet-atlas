"""Saturate by elementary openings. Boundary and terminal inputs only.

Census records never enter the generation. Partial output means that some
parent expansions, some geometric decisions or some terminal inputs are open.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import signal
import time

from general_run import proper, joins, expand, face_tables, as_jsonl, boxes, decide, minimal, check, quotient, key, direct_length_test, edges, links
from seed_boundary import inventory, BASE

ROOT=BASE/'terminal-growth'


def rows(path):
    return [json.loads(s) for s in path.read_text().splitlines()]


def tag(fs):
    return sha256(key(fs).encode()).hexdigest()


def setup(allowed,keep_p=False):
    global ALLOWED,TABLE,KEEP_P
    KEEP_P=keep_p
    ALLOWED=allowed
    TABLE=face_tables(allowed)


def timeout(*_):
    raise TimeoutError('unfinished parent')


def children(data,options=None):
    digest,fs,seconds=data
    counts=Counter()
    out={}
    closed=False
    started=time.monotonic()
    signal.signal(signal.SIGALRM,timeout)
    signal.setitimer(signal.ITIMER_REAL,seconds)
    try:
        for row in joins(fs,ALLOWED,TABLE,keep_p=KEEP_P,options=options,residual=True):
            if all(s.size==1 for s in row.values()): continue
            counts['assigned']+=1
            f,z=expand(fs,row)
            if not proper(f): continue
            # Nonresidual children have their own independent census.
            kind,d,p,u,v=inventory(f)
            if kind!='residual':continue
            counts['residual']+=1
            if not direct_length_test(f,{e for vs,_ in f for e in edges(vs)}):continue
            counts['positive']+=1
            if not minimal(f,z):continue
            counts['elementary']+=1
            check(tag(quotient(f,z))==digest)
            out.setdefault(tag(f),dict(faces=f,zero=sorted(z),d=d))
        closed=True
    except TimeoutError:
        pass
    finally:
        signal.setitimer(signal.ITIMER_REAL,0)
    return dict(parent=digest,complete=closed,counts=counts,next=out,elapsed=round(time.monotonic()-started,3))


def allowed_from_table(path):
    words=json.loads((path/'menu.json').read_text())[0]
    table=(path/'table').read_text().splitlines()
    n,m=map(int,table[0].split())
    return {tuple(words[int(a[3+2*i])] for i in range(int(a[2])))
            for a in map(str.split,table[3+n:3+n+m])}


def save(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,separators=(',',':'))+'\n')
    os.replace(tmp,path)


def wave(front,work,allowed,args):
    todo=[]
    results=[]
    for k,fs in front.items():
        path=work/(k+'.json')
        if path.exists():
            r=json.loads(path.read_text())
            check(k==r['parent'])
            if r['complete'] or not args.retry:
                results.append(r)
                continue
        todo.append((k,fs,args.seconds))
    if todo:
        import multiprocessing as mp
        print('expanding',len(todo),'parents',flush=True)
        with ProcessPoolExecutor(args.workers,mp_context=mp.get_context('spawn'),
                                 initializer=setup,initargs=(allowed,args.keep_p)) as pool:
            for r in pool.map(children,todo):
                path=work/(r['parent']+'.json')
                if path.exists() and not r['complete']:
                    old=json.loads(path.read_text())
                    r['next']={**old['next'],**r['next']}
                save(path,r)
                results.append(r)
                if len(results)%25==0 or not r['complete']:
                    print(len(results),'of',len(front),'incomplete',sum(not x['complete'] for x in results),
                          'pairs',sum(len(x['next']) for x in results),flush=True)
    return results


def fold(job):
    try:
        return decide(job)
    except ArithmeticError:
        return dict(status='undecided')


def run(args):
    if args.table:
        allowed=allowed_from_table(args.table)
    else:
        from open_vertices import allowed_fans
        allowed=allowed_fans()
    work=args.work/"keep-p" if args.keep_p else args.work
    work.mkdir(exist_ok=True,parents=True)
    args.output.mkdir(exist_ok=True,parents=True)
    seeds=rows(args.boundary)
    for path in args.terminals:
        seeds+=rows(path)
    front={tag(r['faces']):r['faces'] for r in seeds}
    seen=set()
    known={k:f for k,f in front.items() if inventory(f)[0]=='residual'}
    waiting={}
    decisions={}
    source={}
    proofs=[]
    missing=[]
    for step in range(61):
        results=wave(front,work,allowed,args)
        seen.update(front)
        for r in sorted(results,key=lambda r:r['parent']):
            if not r['complete']:missing.append(r['parent'])
            for k,c in r['next'].items():
                if k not in known and k not in decisions:
                    waiting.setdefault(k,c)
                    source.setdefault(k,r['parent'])
        if not waiting:break
        front={}
        cases=sorted(waiting.items())
        lines=boxes([links(r['faces']) for k,r in cases])
        check(len(lines)==len(cases))
        jobs=[(i,c['faces'],line,None) for i,((k,c),line) in enumerate(zip(cases,lines),1)]
        with ProcessPoolExecutor(min(len(jobs),args.workers)) as pool:
            verdicts=list(pool.map(fold,jobs))
        for (k,c),verdict in zip(cases,verdicts):
            decisions[k]=verdict['status']
            proofs.append(dict(parent=source[k],**c,decision=verdict))
            if decisions[k]=='realized':
                known[k]=front[k]=c['faces']
        waiting.clear()
        print('wave',step,'known',len(known),Counter(decisions.values()),flush=True)
        if not front:break
    else:raise ValueError('vertex count did not increase')
    summary=dict(boundary=args.boundary.name,keep_p=args.keep_p,seeds=len(seeds),parents=len(seen),expanded=len(seen)-len(missing),
                 unfinished=missing,decisions=Counter(decisions.values()),residual_count=len(known),
                 by_d=Counter(inventory(f)[1] for f in known.values()),input_lists=[str(p.name) for p in args.terminals],
                 scope='Certified discoveries only, unless all terminal sources and every parent are exhausted.')
    (args.output/'types.jsonl').write_text(as_jsonl([dict(d=inventory(f)[1],faces=f) for k,f in sorted(known.items())]))
    (args.output/'proofs.jsonl').write_text(as_jsonl(proofs))
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('summary',len(missing),'unfinished',len(known),'known',summary['by_d'])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs','--terminals',dest='terminals',type=Path,nargs='*',default=[ROOT/'rim/d9/terminal-types9.jsonl'])
    p.add_argument('--boundary',type=Path,default=ROOT/'seeds/screened.jsonl')
    p.add_argument('--table',type=Path)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--seconds',type=float,default=0)
    p.add_argument('--keep-p',action='store_true',help='Only contractions preserving all pentagons')
    p.add_argument('--retry',action='store_true')
    run(p.parse_args())

