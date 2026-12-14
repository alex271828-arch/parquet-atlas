"""Derive the residual cores and run the common opening rule. No reference list.
Run from the project root. The independent boundary is documented in README.md.
"""
import argparse,json,os,shlex,subprocess,sys
from pathlib import Path
from time import monotonic
from early import G,build
import batch,pair,collect,term_search
from saturate import key,rows,check,as_jsonl,ROOT,inventory
from finish_terminals import run as finish
from reconcile import reconcile

def execute(work,workers,lo,hi,single=False):
    binary=work/'search'
    subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-std=c++20','-O3',work/'parallel.cpp','-o',binary],check=True)
    last=len(json.loads((work/'menu.json').read_text())[1])-1
    prefix=work/(f'd{lo}' if single else f'0-{last}')
    env=dict(os.environ,Z_TIMING_LOG=str(prefix.with_suffix('.progress')))
    with prefix.with_suffix('.log').open('w') as log, prefix.with_suffix('.stats').open('w') as stats:
        subprocess.run([binary,work/'table','0',str(last),str(lo),prefix.with_suffix('.maps'),str(workers),'0'],
                      env=env,stdout=log,stderr=stats,check=True)
    print(prefix,prefix.with_suffix('.stats').read_text().strip(),flush=True)

def grow(work,out,workers):
    shared=work/'shared'
    build(shared,'by-R')
    batch.group(shared,7)
    execute(shared,workers,3,7)
    collect.combine(shared,out/'shared',3,7)
    aux=work/'pair'
    pair.pair(aux,shared)
    execute(aux,workers,3,9)
    collect.combine(aux,out/'pair',3,9,'pair')
    charged=work/'front'
    build(charged,'front')
    for d in (8,9):
        execute(charged,workers,d,d,True)
        f=out/'early/front'/f'd{d}'
        term_search.collect(charged,d,f)
        (f/'progress.log').write_text((charged/f'd{d}.progress').read_text())

def extracted(out,workers,replay):
    allrows={}
    totals=[]
    for d in range(3,10):
        paths=[out/('shared' if d<=7 else 'early/front')/f'd{d}', out/'pair'/f'd{d}']
        codes=[]
        for path in paths:
            report=finish(path,path,d,workers=workers,replay=replay,keep_p=True)
            check(report['angular_exhausted'] and not report['open_roots'])
            group=rows(path/f'fixed-terminal-types{d}.jsonl')
            codes.append(set())
            for r in group:
                check(inventory(r['faces'])[:2]==('residual',d))
                code=key(r['faces'])
                codes[-1].add(code)
                allrows.setdefault(code,dict(d=d,faces=r['faces']))
            check(len(codes[-1])==report['terminal_types'])
        a,b=codes
        totals.append(dict(d=d,rank=len(a),pair=len(b),both=len(a&b),union=len(a|b)))
    result=out/'derived.jsonl'
    for dest,data in [(result,as_jsonl(sorted(allrows.values(),key=lambda r:(r['d'],key(r['faces']))))),
                      (out/'derived.json',json.dumps(totals,indent=2)+'\n')]:
        if replay:check(data==dest.read_text())
        else:dest.write_text(data)
    print(totals,flush=True)
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['run','grow','extract','verify','open','reconcile'])
    parser.add_argument('output',type=Path)
    parser.add_argument('--work',type=Path)
    parser.add_argument('--table',type=Path,help='Optional previously generated unrestricted collar table')
    parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args()
    out=args.output.resolve()
    work=(args.work or out/'work').resolve()
    a,n=args.action,args.workers
    check(n>0)
    out.mkdir(exist_ok=True,parents=True)
    start=monotonic()
    if a in ('run','grow'):
        if any((work/k).exists() for k in ['shared','front','pair','parents']):parser.error('Use a fresh work directory')
        grow(work,out,n)
    derived=out/'derived.jsonl'
    if a in ('extract','run','verify'):extracted(out,n,a=='verify')
    if a in ('run','open','verify'):
        cmd=[sys.executable,G/'uniform.py','check' if a=='verify' else 'open',out/'opened','--inputs',derived]
        if a!='verify':cmd+=['--work',work/'parents','--table',args.table or work/'shared','--workers',str(n)]
        subprocess.run(cmd,check=True)
    if a in ('run','reconcile'):
        reconcile(out/'whole',n,out/'opened/types.jsonl',derived)
    print('Elapsed',monotonic()-start,flush=True)
if __name__=='__main__':main()
