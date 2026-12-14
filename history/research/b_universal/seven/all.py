"""Exhaust every contributing angular base with no label above six.

Build from the seven facial words. Run both parts of the vertex search,
audit the logs, invert the operations and replay all final decisions.
Use --mode assemble to process two completed worker runs.
"""
from pathlib import Path
import os,json,hashlib,gzip,argparse,subprocess,sys,shutil


HERE=Path(__file__).resolve().parent
HOME=HERE.parents[2]
PY=[sys.executable,'-B']


def prepare(work):
    for f in ('build7.py','order.py','marks.py'):
        subprocess.run([*PY,HERE/f,work],check=True)
    for f in ('pins','search'):
        shutil.copy(work/f,work/'ordered'/f)

def ranges(work):
    nr=json.loads((work/'menu.json').read_text())[2]['roots']
    m=len((work/'marked/marks').read_text().splitlines())
    assert nr>3 and m>0
    return [(work/'ordered','g',0,nr-3),(work/'marked','g',0,m)]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def launch(part,workers):
    work,name,i,j=part
    work.mkdir(exist_ok=True)
    with open(work/f'{name}.log','w') as log,open(work/f'{name}.stats','w') as stats:
        subprocess.run(['./search','table',str(i),str(j-1),'0',name+'.maps',str(workers)],
                       cwd=work,stdout=log,stderr=stats,env={**os.environ,'Z_TIMING_LOG':name+'.progress'},check=True)
    print((work/f'{name}.stats').read_text(),flush=True)

def check(work,out):
    out.mkdir(exist_ok=True,parents=True)
    inputs=[]
    totals=[]
    # Each manifest is relative to the directory where the worker was built or run.
    for directory in (work, work/'ordered', work/'marked'):
        manifest=directory/'inputs.sha256'
        if manifest.exists():
            for row in manifest.read_text().splitlines():
                digest,file=row.split()
                assert sha(directory/file)==digest, (directory,file)
    assert sha(work/'ordered/pins')==sha(work/'pins')
    assert sha(work/'ordered/remainder')==sha(work/'marked/table')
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
        name=folder.name
        packed=out/f'{name}.maps.gz'
        packed.write_bytes(gzip.compress(b''.join(lines),mtime=0))
        inputs.append(packed)
        for p in [transcript,stats]:
            shutil.copy(p,out/(name+p.suffix))
        totals.append(dict(first=first,last=last-1,mode=folder.name,nodes=nodes,closed=closed,sha256=sha(packed)))

    info={str((d/p).relative_to(work)):sha(d/p)
          for d in [work,work/'marked'] for p in ('table','pins','parallel.cpp','dyadic.hpp','flex.hpp',
                                            'metric.hpp','narrow.hpp','rim.hpp','vertex_domains.hpp','worker.hpp')}
    for p in ['ordered/table','ordered/menu.json','marked/marks']:
        info[p]=sha(work/p)
        if Path(p).name!='table':
            shutil.copy(work/p,out/Path(p).name)
    report=dict(runs=totals,nodes=sum(a['nodes'] for a in totals),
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
    if a.mode=='run':
        for part in parts:launch(part,a.workers)
    files=check(work,out)
    workers=['--workers',str(a.workers)]
    subprocess.run([*PY,HERE.parent/'five/decode.py',out/'menu.json',out/'raw.json.gz',*files,*workers],check=True)
    stop = ['--screen-only'] if a.screen_only else []
    subprocess.run([*PY,HERE/'finish.py',out/'raw.json.gz',out,*workers,'--replay',*stop],check=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions are required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=['run','prepare','assemble'],default='run')
    p.add_argument('--work',type=Path,default=HOME/'tmp/b-universal/seven/fresh')
    p.add_argument('--out',type=Path,default=HOME/'output/b-universal/seven')
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--screen-only',action='store_true',help='stop before inverse operations')
    args=p.parse_args()
    main(args)

