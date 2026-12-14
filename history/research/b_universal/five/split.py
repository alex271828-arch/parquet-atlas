"""Exhaust all five-word angular bases with a B lift and no uncut positive metric.

Without options, rebuild, grow and check all parts. For distributed execution
use --mode prepare, --mode part --part I, --mode assemble, in that order.
Only the scheduling ranges and the choice of root change between parts.
"""
from pathlib import Path
import os,json,hashlib,gzip,argparse,subprocess,sys,shutil,shlex
from trim import write

HERE=Path(__file__).resolve().parent
HOME=HERE.parents[2]
PY=[sys.executable,'-B']
CUT=896

def prepare(work):
    subprocess.run([*PY,HERE/'build.py',work],check=True)
    subprocess.run([*PY,HERE/'pins.py',work],check=True)
    write(work/'table',work/'remainder',CUT)
    subprocess.run([*PY,HERE/'marked.py',work,'remainder','active'],check=True)
    shutil.copy(work/'remainder',work/'active/table')
    subprocess.run([*shlex.split(os.getenv('CXX','c++')),'-O3','-std=c++20','parallel.cpp','-o','search'],
                   cwd=work/'active',check=True)

def ranges(work):
    n=json.loads((work/'menu.json').read_text())[2]['roots']
    assert n>CUT
    m=len((work/'active/marks').read_text().splitlines())
    assert m>0
    return [(work,'s0',0,555),(work,'s555',555,557),(work,'s557',557,CUT),
            (work/'active','m',0,m)]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def launch(part,workers):
    work,name,i,j=part
    with open(work/f'{name}.log','w') as log,open(work/f'{name}.stats','w') as stats:
        subprocess.run(['./search','table',str(i),str(j-1),'0',name+'.maps',str(workers)],
                       cwd=work,stdout=log,stderr=stats,env={**os.environ,'Z_TIMING_LOG':name+'.progress'},check=True)
    print((work/f'{name}.stats').read_text(),flush=True)

def check(work,out):
    out.mkdir(exist_ok=True,parents=True)
    inputs=[]
    totals=[]
    for folder,name,first,last in ranges(work):
        raw=folder/f'{name}.maps'
        transcript=folder/f'{name}.log'
        stats=folder/f'{name}.stats'
        r=json.loads(stats.read_text())
        assert not r['timed_out'] and r['open_roots']==0
        assert r['roots']==r['started_roots']==last-first
        nodes=closed=0
        ids=set()
        for line in transcript.read_text().splitlines():
            idx,visits,kept,done,secs,available,missed,weighted,rejected=line.split()
            idx=int(idx)
            assert first<=idx<last and idx not in ids
            ids.add(idx)
            assert int(done)==1 and int(missed)==0 and int(available)==(1<<13)-1
            nodes+=int(visits)
            closed+=int(kept)
        assert ids==set(range(first,last))
        with raw.open('rb') as f:
            lines=sorted(f)
        assert len(lines)==r['closed']==closed and nodes==r['nodes']
        packed=out/f'{name}.maps.gz'
        packed.write_bytes(gzip.compress(b''.join(lines),mtime=0))
        inputs.append(packed)
        for p in [transcript,stats]:
            if p.resolve()!=(out/p.name).resolve():shutil.copy(p,out)
        totals.append(dict(first=first,last=last-1,mode="marked" if name=="m" else "Z",nodes=nodes,closed=closed,sha256=sha(packed)))

    info={str((d/p).relative_to(work)):sha(d/p)
          for d in [work,work/'active'] for p in ('table','pins','parallel.cpp','dyadic.hpp','flex.hpp',
                                            'metric.hpp','narrow.hpp','rim.hpp','vertex_domains.hpp','worker.hpp')}
    for p in ['menu.json','active/marks']:
        info[p]=sha(work/p)
        shutil.copy(work/p,out/Path(p).name)
    report=dict(runs=totals,prefix=CUT,nodes=sum(a['nodes'] for a in totals),
                closed=sum(a['closed'] for a in totals),files=info)
    (out/'coverage.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report,flush=True)
    return inputs

def main(a):
    work=a.work.resolve()
    out=a.out.resolve()
    if a.mode in ('run','prepare'):
        prepare(work)
        if a.mode=='prepare':return
    parts=ranges(work)
    if a.mode=='part':
        launch(parts[a.part],a.workers)
        return
    if a.mode=='run':
        for part in parts:launch(part,a.workers)
    files=check(work,out)
    workers=['--workers',str(a.workers)]
    subprocess.run([*PY,HERE/'decode.py',work/'menu.json',out/'raw.json.gz',*files,*workers],check=True)
    subprocess.run([*PY,HERE/'finish.py',out/'raw.json.gz',out,*workers,'--replay'],check=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions are required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['run','prepare','part','assemble'],default='run')
    p.add_argument('--work',type=Path,default=HOME/'tmp/b-universal/five/split-fresh')
    p.add_argument('--out',type=Path,default=HOME/'output/b-universal/five-split')
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--part',type=int,choices=range(4))
    args=p.parse_args()
    if args.mode=='part' and args.part is None:p.error('specify --part 0..3')
    main(args)

