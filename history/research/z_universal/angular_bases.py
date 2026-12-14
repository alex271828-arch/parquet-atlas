"""Generate the five-word hierarchy. No reference list is an input.

The default search has deterministic per-root limits. A complete rooted
search requires --unlimited and successful geometry checks. Comparison
against an older proof is a different command in angular_compare.py.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
PY=[sys.executable,'-B']
LIMITS=(150,250,500,1000,3000)


def run(*args):
    subprocess.run([*PY,*args],check=True)


def restrict(data,ids,path):
    """Retain every orientation of each listed family, preserving star indices."""
    nw,nt=map(int,data[0].split())
    start=3+nw
    renumber={v:i for i,v in enumerate(ids)}
    rows=[]
    for line in data[start:start+nt]:
        j,tail=line.split(' ',1)
        if int(j) in renumber:rows.append(f'{renumber[int(j)]} {tail}')
    path.write_text('\n'.join([f'{nw} {len(rows)}',*data[1:start],*rows,*data[start+nt:]])+'\n')


def audit(ids,log,maps,cap,stats):
    rows=[s.split() for s in log.read_text().splitlines()]
    assert [int(r[0]) for r in rows]==list(range(len(ids)))
    open_ids=[]
    nodes=closed=0
    for j,n,k,done,secs,available,missed,weighted,rejected in rows:
        nodes+=int(n)
        closed+=int(k)
        assert int(available)==8191 and int(done) in (0,1)
        assert int(missed)==(0 if int(done) else 8191)
        if not int(done):
            assert cap and int(n)==cap
            open_ids.append(ids[int(j)])
    with maps.open('rb') as f:assert closed==sum(1 for _ in f)
    if stats:
        assert (nodes,closed,len(ids),len(open_ids))==tuple(
            stats[k] for k in ['nodes','closed','started_roots','open_roots'])
    return dict(roots=len(ids),nodes=nodes,closed=closed,limit=cap,
                exhausted=len(ids)-len(open_ids),open_ids=open_ids)


def growth(work,out,workers,unlimited=False):
    out.mkdir(parents=True,exist_ok=True)
    menu=work/'menu.json'
    shutil.copyfile(menu,out/'menu.json')
    words,rings,info=json.loads(menu.read_text())
    assert len(rings)==info['roots']==info['retained']
    all_ids=list(range(len(rings)))
    table=(work/'table').read_text().splitlines()
    reports={}
    paths=[]
    def search(name,ids,cap,free):
        path=work/(name+'.maps')
        log=out/(name+'.log')
        stats=out/(name+'.stats')
        env=dict(os.environ,CAP=str(cap),Z_TIMING_LOG=name+'.progress')
        env.pop('FIVE_FREE',None)
        if free:
            env['FIVE_FREE']='1'
            restrict(table,ids,work/'active')
        with log.open('w') as f,stats.open('w') as g:
            subprocess.run(['./search','active' if free else 'table','0',str(len(ids)-1),
                            '0',path,str(workers)],cwd=work,env=env,stdout=f,stderr=g,check=True)
        row=audit(ids,log,path,cap,json.loads(stats.read_text()))
        reports[name]=row
        paths.append(path)
        print(name,row['exhausted'],'of',len(ids),'roots exhausted,',row['closed'],'closed maps',flush=True)
        return row['open_ids']

    # Every completion occurs in the tree of its least collar.
    search('ordered',all_ids,0 if unlimited else 90000,False)
    # Alternative roots expose completions deep in the first search.
    # A completely searched collar may be dropped in subsequent rounds.
    # No unfinished tree is counted as exhausted.
    if not unlimited:
        ids=all_ids
        for j,cap in enumerate(LIMITS):
            if not ids:break
            ids=search('round'+str(j),ids,cap,True)
    write_coverage(out,reports)
    run(HERE.parent/'b_universal/five/decode.py',menu,out/'raw.json.gz',*paths,'--workers',str(workers))


def write_coverage(out,reports):
    rings=json.loads((out/'menu.json').read_text())[1]
    with (out/'open-roots.tsv').open('w') as f:
        print('index','face','stars',file=f,sep='\t')
        for i in reports['ordered']['open_ids']:
            print(i,''.join(w[0] for w in rings[i]),' '.join(rings[i]),file=f,sep='\t')
    doc=dict(runs=reports,ordered_complete=not reports['ordered']['open_ids'],
             nodes=sum(q['nodes'] for q in reports.values()),closed=sum(q['closed'] for q in reports.values()))
    (out/'coverage.json').write_text(json.dumps(doc,indent=2)+'\n')


def main(a):
    out,work=a.out.resolve(),a.work.resolve()
    src=out/'search'
    w=['--workers',str(a.workers)]
    if not a.from_raw:
        if not a.prepared:run(HERE/'angular_build.py',work)
        growth(work,src,a.workers,a.unlimited)
    run(HERE/'angular_sieve.py',src,*w)
    run(HERE/'angular_select.py',out/'recognition',src,*w)
    run(HERE/'angular_lift.py',out/'recognition',out,*w)
    run(HERE/'angular_summary.py',out)
    cover=json.loads((src/'coverage.json').read_text())
    recog=json.loads((out/'recognition/recognition.json').read_text())
    print('Ordered roots still open:',len(cover['runs']['ordered']['open_ids']))
    print('Unresolved equiangular maps:',recog['faces'].get('unresolved',0))
    if a.unlimited and (not cover['ordered_complete'] or recog['faces'].get('unresolved',0)):
        raise RuntimeError('unresolved cases')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--work',type=Path,default=ROOT/'tmp/z-angular/fresh')
    p.add_argument('--out',type=Path,default=ROOT/'output/z-universal/angular-fresh')
    p.add_argument('--unlimited',action='store_true',help='remove per-root limit, allow work stealing')
    p.add_argument('--prepared',action='store_true',help='worker and table already built')
    p.add_argument('--from-raw',action='store_true',help='start with the angular maps from growth')
    args=p.parse_args()
    if args.workers<1:p.error('specify a positive number of workers')
    main(args)
