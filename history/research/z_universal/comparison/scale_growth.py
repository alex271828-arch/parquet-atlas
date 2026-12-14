"""Time one grouped pass Z inventory at a time, sharing its degree histograms.

The root scheduler uses all requested CPUs on the current inventory. A
deadline stops growth, and every interrupted or unvisited root stays open.
Only exhaustive, small angular outputs proceed to timed metric decisions.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic, process_time

import shared_growth as g


def save(path, data):
    tmp = path.with_suffix('.part')
    tmp.write_text(json.dumps(data, separators=(',', ':'))+'\n')
    tmp.replace(path)


def tables(group, folder):
    v,p,t,r,u = group
    inv = {k:n for k,n in zip('TRAZP',(t,r,u-2,2,p)) if n}
    table = g.CollarTable(inv)
    if table.vertices != v:
        raise ValueError('bad vertex count')
    _, domains = g.filtered_menu(table,128,cache_dir=folder/'menu')
    rows = g.pack(domains)
    menus = {}
    jobs, empty = [], []
    for hist in g.degree_histograms(v,2*(v+sum(inv.values())-2)):
        key = tuple(min(n,5) for n in hist)
        if key not in menus:
            allowed,_,_,roots = g.prepare(rows,key,inv,True,None)
            menus[key] = allowed,roots
        allowed, roots = menus[key]
        if roots:
            jobs.append(dict(inventory=inv, histogram=hist, rows=allowed,
                             grouped=True, roots=roots, rooted=0))
        else:
            empty.append(hist)
    return jobs, empty, len(rows)


def growth(jobs, path, result, args):
    table, maps = path/'table', path/'maps'
    words, roots = g.write_table(table,jobs,128,128)
    result.update(roots=len(roots),job_roots=sum(x['roots'] for x in jobs))
    print('  search', result['id'], 'shared roots', len(roots),
          'job roots', result['job_roots'],flush=True)
    cmd=[args.worker.resolve(),table,'0',str(len(roots)-1),'0',maps,str(args.workers),str(args.seconds)]
    before=monotonic()
    proc=subprocess.run(cmd,capture_output=True,text=True)
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    info=json.loads(proc.stderr)
    lines=sorted((line.split() for line in proc.stdout.splitlines()),key=lambda x:int(x[0]))
    if [int(line[0]) for line in lines]!=list(range(len(roots))):
        raise RuntimeError('missing root')
    counts=Counter()
    for root,line in zip(roots,lines):
        idx,nodes,closed,done,elapsed,mask,cut,weighted,rejects=line
        mask,cut=int(mask),int(cut)
        if mask!=root['roots'] or cut & ~mask or int(done)!=int(not cut):
            raise RuntimeError('inconsistent result')
        counts.update(nodes=int(nodes),rooted=int(closed),open_roots=int(bool(cut)),
                      open_job_roots=cut.bit_count(), weighted_nodes=int(weighted),
                      fold_rejects=int(rejects))
    if (counts['nodes']!=info['nodes'] or info['roots']!=len(roots)
            or counts['open_roots']!=info.get('open_roots',counts['open_roots'])
            or counts['rooted']!=info.get('closed',counts['rooted'])
            or (not counts['open_roots'] and info['started_roots']!=len(roots))):
        raise RuntimeError('incorrect totals')
    result.update(counts)
    result.update(info)
    result.update(search_elapsed=round(monotonic()-before,4),
                  cpu_equivalent=round(info['cpu_seconds']/info['wall_seconds'],2),
                  sewing_exhausted=not counts['open_roots'])
    (args.out/(result['id']+'.roots')).write_text(''.join(' '.join(line)+'\n' for line in lines))
    if not result['sewing_exhausted'] or counts['rooted']>args.max_records:
        return None
    records={}
    if g.read_maps(maps,words,jobs,records)!=counts['rooted']:
        raise RuntimeError('missing map')
    return [records[k] for k in sorted(records)]


def run(sample, args):
    start, cpu = monotonic(), process_time()
    group = sample['group']
    name = sample['id']
    print('START',name,group,flush=True)
    row=dict(seconds_limit=args.seconds,id=name,group=group,roots=0,job_roots=0,nodes=0,open_roots=0,open_job_roots=0,
             rooted=0,sewing_exhausted=True,cpu_seconds=0,wall_seconds=0,
             active_workers=0,started_roots=0,workers=args.workers,timed_out=False,
             candidate_maps=None,decisions={},exhausted=False)
    jobs,empty,n=tables(group,args.out)
    row.update(histograms=len(empty)+len(jobs),empty_histograms=len(empty),collars=n,
               menus_seconds=round(monotonic()-start,4))
    if len(jobs)>64:
        raise RuntimeError('multiple batches required')
    records=[]
    if jobs:
        with TemporaryDirectory(dir=args.out) as folder:
            records=growth(jobs, Path(folder), row, args)
    row.update(setup_seconds=round(monotonic()-start-row.get('search_elapsed',0),4),
               python_cpu=round(process_time()-cpu,4))
    if records is not None:
        row['candidate_maps']=len(records)
        if not records:
            row['exhausted']=True
        elif len(records)<=args.metric_limit:
            print('  geometry',name,len(records),flush=True)
            before=monotonic()
            with ProcessPoolExecutor(max_workers=min(args.workers,len(records))) as pool:
                records=list(pool.map(partial(g.evaluate,bins=128,milliseconds=args.metric_ms),records))
            row['geometry_seconds']=round(monotonic()-before,4)
            row['decisions']=dict(Counter(x['decision']['status'] for x in records))
            row['exhausted']='unknown' not in row['decisions']
        if records:
            save(args.out/(name+'.maps.json'),records)
    row.update(elapsed=round(monotonic()-start,4))
    save(args.out/(name+'.json'),row)
    print('DONE',name,'elapsed',row['elapsed'],'growth wall',row['wall_seconds'],
          'growth CPU',row['cpu_seconds'],'nodes',row['nodes'],'open roots',row['open_roots'],
          'of',row['roots'],'angular',row['candidate_maps'],'metric',row['decisions'], flush=True)
    return row


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('plan',type=Path)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--worker',type=Path,required=True)
    p.add_argument('--workers',type=int,default=32)
    p.add_argument('--seconds',type=float,default=20)
    p.add_argument('--metric-limit',type=int,default=32)
    p.add_argument('--metric-ms',type=int,default=15000)
    p.add_argument('--max-records',type=int,default=5000)
    p.add_argument('--only',nargs='+')
    args=p.parse_args()
    plan=json.loads(args.plan.read_text())
    entries=plan.get('controls',[dict(id='c21',group=[21,3,9,1,9])])+plan['samples']+plan['stress']
    if args.only:
        entries=[next(r for r in entries if r['id']==n) for n in args.only]
    args.out.mkdir(parents=True,exist_ok=True)
    summary=dict(workers=args.workers,seconds=args.seconds,metric_ms=args.metric_ms,
                 metric_limit=args.metric_limit,bins=128,grid=128,rows=[])
    for sample in entries:
        args.seconds=sample.get('seconds',summary['seconds'])
        row=run(sample,args)
        summary['rows'].append(row)
        save(args.out/'results.json',summary)
    print('FINISHED',len(entries),flush=True)


if __name__=='__main__':
    main()
