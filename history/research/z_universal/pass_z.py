"""Enumerate a pass Z stratum, or run the same procedure over the full curvature range.

From the face alphabet, enumerate marked spherical maps, match their spherical
vertex links, then check strict convex realization. A timeout remains open.
Each result file is JSON Lines: the witness or open records followed by the
stratum's exhaustion summary. Only the finished file is published.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
import json
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic

import maps
import metric
from face_budgets import inventories, plan
from mixed_links import test as match_links

ROOT = Path(__file__).resolve().parents[2]


def scopes(through):
    for cell in plan()['strata']:
        if cell['vertices'] <= through:
            yield cell['vertices'],cell['pentagons']


def evaluate(record, bins, milliseconds):
    faces = record['faces']
    decision = match_links(faces, bins)
    if decision['status'] == 'possible':
        decision = metric.decide(faces, milliseconds)
    if decision['status'] == 'realized':
        decision['replayed_strict_supports'] = metric.verify(faces, decision['coordinates'])
    if decision['status'] not in ('excluded', 'realized', 'unknown'):
        raise ValueError(f"unexpected metric status {decision['status']}")
    result=dict(id=record['id'], faces=faces, decision=decision)
    if 'canonical_code' in record:
        result['canonical_code']=record['canonical_code']
    return result


def ordered_results(stream, pool, workers, bins, milliseconds):
    # Limit in-flight work so a long census never has to live in memory.
    if pool is None:
        for line in stream:
            yield evaluate(json.loads(line), bins, milliseconds)
        return
    from collections import deque
    pending = deque()
    for line in stream:
        pending.append(pool.submit(evaluate, json.loads(line), bins, milliseconds))
        if len(pending) >= 2*workers:
            yield pending.popleft().result()
    for promise in pending:
        yield promise.result()


def run(vertices, pentagons, counts, destination, *, workers=1, bins=32, timeout_ms=10000):
    start = monotonic()
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='pass-z-') as directory:
        raw = Path(directory)/'candidates.jsonl'
        census = maps.generate(vertices,pentagons,raw,counts=counts)
        totals, stages = Counter(), Counter()
        # For small experiments include the complete list of exclusion reasons.
        exclusions = [] if census['candidates'] <= 64 else None
        pool = ProcessPoolExecutor(workers) if workers > 1 and census['candidates'] > 1 else nullcontext(None)
        temp = None
        try:
            with raw.open() as stream, pool as executor, NamedTemporaryFile(
                    'w', dir=destination.parent, delete=False) as out:
                temp = Path(out.name)
                for result in ordered_results(stream,executor,workers,bins,timeout_ms):
                    verdict = result['decision']
                    status = verdict['status']
                    totals[status] += 1
                    stages[verdict['stage']] += 1
                    if status == 'excluded':
                        if exclusions is not None:
                            exclusions.append(dict(id=result['id'], **verdict))
                    else:
                        print(json.dumps(result,separators=(',',':')),file=out)
                if sum(totals.values()) != census['candidates']:
                    raise RuntimeError('a geometry decision is missing')
                summary = dict(scope=dict(vertices=vertices,pentagons=pentagons,exact_face_counts=counts),
                               topology=census, fold_cells=bins, decisions=dict(stages),
                               closed_types=totals['realized'], open=totals['unknown'],
                               exhausted=census['topology_exhausted'] and not totals['unknown'],
                               seconds=round(monotonic()-start,4))
                if exclusions is not None:summary['exclusions']=exclusions
                print(json.dumps(dict(summary=summary),separators=(',',':')),file=out)
            temp.replace(destination)
        finally:
            if temp is not None:temp.unlink(missing_ok=True)
    return summary


def collar_inventory_job(args):
    from collar_search import candidates
    budget, bins, milliseconds, seconds, row_limit, node_limit = args
    inventory = dict(zip('TRAZP',budget))
    census = candidates(inventory,bins=bins,seconds=seconds,row_limit=row_limit,node_limit=node_limit)
    outcomes = [evaluate(record,bins,milliseconds) for record in census.pop('surfaces')]
    return census,outcomes


def run_collars(v, p, counts, destination, *, workers, bins, timeout_ms, seconds, row_limit, node_limit):
    """Different exact inventories cannot give the same angle-labelled map."""
    started = monotonic()
    def selected(budget):
        t,r,a,z,_ = budget
        full = dict(T=t,R=r,A=a,Z=z,Q=r+a+z)
        return all(full[k]==n for k,n in counts.items())
    jobs = [(budget,bins,timeout_ms,seconds,row_limit,node_limit)
            for _,budget in inventories(v,p) if selected(budget)]
    pool = ProcessPoolExecutor(workers) if workers>1 and len(jobs)>1 else nullcontext(None)
    destination.parent.mkdir(parents=True,exist_ok=True)
    temp = None
    try:
        with pool as executor, NamedTemporaryFile('w',dir=destination.parent,delete=False) as out:
            temp = Path(out.name)
            totals = Counter()
            open_inventories = 0
            results = executor.map(collar_inventory_job,jobs) if executor else map(collar_inventory_job,jobs)
            for census, outcomes in results:
                open_inventories += int(not census['exhausted'])
                # A small control records the entire inventory calculation.
                # A larger run keeps counts and any unresolved reason.
                if len(jobs)>1 and census['exhausted']:
                    census.pop('branches',None)
                print(json.dumps(dict(inventory_search=census),separators=(',',':')),file=out)
                for item in outcomes:
                    status = item['decision']['status']
                    totals[status] += 1
                    if status!='excluded':
                        print(json.dumps(item,separators=(',',':')),file=out)
            summary = dict(scope=dict(vertices=v,pentagons=p,exact_face_counts=counts),
                           engine='collars',inventories=len(jobs),open_inventories=open_inventories,
                           candidates=sum(totals.values()),closed_types=totals['realized'],
                           open_metrics=totals['unknown'],exhausted=not(open_inventories or totals['unknown']),
                           seconds=round(monotonic()-started,4))
            print(json.dumps(dict(summary=summary),separators=(',',':')),file=out)
        temp.replace(destination)
    finally:
        if temp is not None:temp.unlink(missing_ok=True)
    return summary


def run_cell(v, p, counts, target, settings, workers):
    options = dict(workers=workers,bins=settings.bins,timeout_ms=settings.timeout_ms)
    if settings.engine=='maps':
        data = run(v,p,counts,target,**options)
    else:
        data = run_collars(v,p,counts,target,**options,seconds=settings.seconds,
                           row_limit=settings.row_limit,node_limit=settings.node_limit)
    print(f"V={v} p={p}: {data['closed_types']} realized, exhausted={data['exhausted']} "
          f"({data['seconds']} s). {target}",flush=True)
    return dict(vertices=v,pentagons=p,result=target.name,closed_types=data['closed_types'],
                exhausted=data['exhausted'])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('vertices',type=int,nargs='?')
    cli.add_argument('pentagons',type=int,nargs='?')
    batch=cli.add_mutually_exclusive_group()
    batch.add_argument('--through',type=int,metavar='V',help='all curvature-eligible strata up to V')
    batch.add_argument('--all',action='store_true',help='all curvature-eligible strata through 60 vertices')
    cli.add_argument('--plan',action='store_true',help='list the requested strata without running them')
    cli.add_argument('--engine',choices=('maps','collars'),default='maps',
                     help='enumerate face maps directly, or assemble them from complete face neighborhoods')
    cli.add_argument('--workers',type=int,default=1,help='parallel strata, or parallel work within a single stratum')
    cli.add_argument('--bins',type=int,default=32,help='outward fold cells; default 32')
    cli.add_argument('--timeout-ms',type=int,default=10000,help='per-map geometry budget; 0 allows the unbounded final solver')
    cli.add_argument('--output-dir',type=Path,default=ROOT/'output/z-universal')
    cli.add_argument('--seconds',type=float,default=30,help='collar search target seconds per inventory')
    cli.add_argument('--row-limit',type=int,default=4000,help='maximum distinct initial collars per inventory')
    cli.add_argument('--node-limit',type=int,default=200000,help='gluing states per collar multiplicity assignment')
    for k,name in zip('TQRAZ',('triangles','quadrilaterals','rectangles','parallelograms','trapezoids')):
        cli.add_argument('--'+name,dest=k,type=int)
    a=cli.parse_args()
    if a.workers < 1 or a.bins < 2 or a.timeout_ms < 0 or min(a.seconds,a.row_limit,a.node_limit)<=0:
        cli.error('invalid worker count, fold resolution or search budget')
    counts={k:getattr(a,k) for k in 'TQRAZ' if getattr(a,k) is not None}
    if any(q<0 for q in counts.values()):cli.error('face counts must be nonnegative')
    if a.all or a.through is not None:
        if a.vertices is not None or a.pentagons is not None:cli.error('choose a single stratum or a batch')
        end = 60 if a.all else a.through
        if not 4<=end<=60:cli.error('vertex upper bound must be in 4..60')
        cells=list(scopes(end))
    else:
        if a.vertices is None or not 4<=a.vertices<=60 or a.pentagons is None or not 0<=a.pentagons<=12:
            cli.error('supply V and p, or request --through V or --all')
        cells=[(a.vertices,a.pentagons)]
    if a.plan:
        cellset = set(cells)
        budgets = inventories(a.vertices,a.pentagons)
        result = Counter()
        for v,(t,r,aa,z,p) in budgets:
            full = dict(T=t,R=r,A=aa,Z=z,Q=r+aa+z)
            if (v,p) in cellset and all(full[k]==n for k,n in counts.items()):
                result[v,p]+=1
        print(json.dumps(dict(vertex_pentagon_strata=len(result),exact_face_inventories=sum(result.values()),
                              strata=[dict(vertices=v,pentagons=p,inventories=n)
                                      for (v,p),n in sorted(result.items())]),indent=2))
        sys.exit(0)
    suffix=''.join('-'+k+str(n) for k,n in counts.items())
    engine_suffix='' if a.engine=='maps' else '-collars'
    work=[(v,p,counts,a.output_dir/f'V{v}-p{p}{suffix}{engine_suffix}.jsonl',a) for v,p in cells]
    if len(work)>1 and a.workers>1:
        with ProcessPoolExecutor(a.workers) as pool:
            results=[future.result() for future in as_completed([pool.submit(run_cell,*job,1) for job in work])]
    else:
        results=[run_cell(*job,a.workers) for job in work]
    all_done=all(cell['exhausted'] for cell in results)
    if a.all or a.through is not None:
        a.output_dir.mkdir(parents=True,exist_ok=True)
        name='all' if a.all else f'through-{a.through}'
        manifest=a.output_dir/f'{name}-{a.engine}{suffix}.json'
        batch_result=dict(exhausted=all_done,closed_types=sum(row['closed_types'] for row in results),
                          strata=sorted(results,key=lambda row:(row['vertices'],row['pentagons'])))
        with NamedTemporaryFile('w',dir=a.output_dir,delete=False) as f:
            json.dump(batch_result,f,indent=2); f.write('\n')
        Path(f.name).replace(manifest)
        print(f"{len(results)} strata, {batch_result['closed_types']} realized, exhausted={all_done}. {manifest}")
    sys.exit(0 if all_done else 2)
