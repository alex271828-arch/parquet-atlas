"""Exhaust one pass Z inventory from its face counts using exact vertex-star counts."""
from argparse import ArgumentParser
from collections import Counter
from contextlib import contextmanager, nullcontext
from itertools import islice
import signal
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import monotonic

from collars import CollarTable, WORDS, diagram, pack
from collar_search import register_surface
from face_budgets import inventories
from pass_z import evaluate
from profile_gluing import assemble, build_gluer
from star_partition import iter_star_profiles
from star_partition_filter import support

ROOT=Path(__file__).resolve().parents[2]


def check_map(args):
    record,bins,milliseconds,deadline=args
    with inventory_deadline(deadline):
        return evaluate(record,bins,milliseconds)


@contextmanager
def inventory_deadline(deadline):
    """Interrupt expensive Python passes as well as a waiting native child."""
    if deadline is None:
        yield
        return
    left=deadline-monotonic()
    if left<=0:
        raise TimeoutError("inventory deadline")
    previous=signal.getsignal(signal.SIGALRM)
    previous_timer=signal.getitimer(signal.ITIMER_REAL)
    if previous_timer[0]:
        raise RuntimeError("inventory worker already has an active real-time timer")
    def expired(signum,frame):
        raise TimeoutError("inventory deadline")
    signal.signal(signal.SIGALRM,expired)
    try:
        signal.setitimer(signal.ITIMER_REAL,left)
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL,0)
        signal.signal(signal.SIGALRM,previous)


def census(inventory,workers,bins,node_limit,metric_ms,*,binary=None,deadline=None,
           batch_size=4096,profile_limit=None,collar_limit=None,detailed=True,
           grouped_obliques=False,known_admissible=False,implicit=False,menu_cache=None):
    """Exhaust one face budget, optionally varying the A/Z split at fixed A+Z.

    Only a finished profile stream, finished sewing branches and decided metrics
    certify exhaustion. A limit returns observed positives and an open reason.
    """
    start=monotonic()
    if grouped_obliques:
        u=inventory.get('A',0)+inventory.get('Z',0)
        if u<2:
            raise ValueError('grouped pass Z requires at least two oblique faces')
        inventory=dict(inventory,A=u-2,Z=2)
    inventory={k:n for k,n in inventory.items() if n}
    p=inventory.get('P',0)
    darts=sum(len(WORDS[k])*n for k,n in inventory.items())
    v=2+darts//2-sum(inventory.values())
    budget=tuple(inventory.get(k,0) for k in 'TRAZP')
    if darts%2 or not 4<=v<=60 or p>12 or (not known_admissible and (v,budget) not in inventories(v,p)):
        return dict(inventory=inventory,grouped_obliques=grouped_obliques,exhausted=True,closed_types=0,maps=[],
                    reason='incompatible vertex, angle, or Euler totals')
    if batch_size<1 or workers<1 or (profile_limit or 0)<0 or (collar_limit or 0)<0:
        raise ValueError('invalid inventory search limits')

    profile_count=0
    generated=0
    stars=[]
    rows=[]
    trace=[]
    cases=[]
    sewing_counts=Counter()
    open_profiles=0
    stream_exhausted=False
    maps={}
    discovered={}
    reason=None
    sewing_seconds=0.
    phase='vertex and facet angles'
    def record(sewing,pool):
        nonlocal phase,open_profiles,sewing_seconds
        for k in ('eligible_profiles','degree_histograms','charged_partitions','nodes','rooted','roots','completed_roots'):
            if k in sewing:sewing_counts[k]+=sewing[k]
        open_profiles+=int(not sewing['exhausted'])
        sewing_seconds+=sewing.get('seconds',0.)
        cases.extend(sewing.get('cases',[]))
        phase='metric decision'
        fresh=[]
        for obj in sewing['surfaces']:
            if register_surface(discovered,obj):
                fresh.append((obj,bins,metric_ms))
        outcomes=(pool.map(check_map,[(*job,deadline) for job in fresh]) if pool is not None
                  else (evaluate(*job) for job in fresh))
        for row in outcomes:
            register_surface(maps,row)

    try:
        with inventory_deadline(deadline):
            table=CollarTable(inventory)
            if menu_cache is not None:
                from global_collar_menu import filtered_menu
                phase='shared angular collar menu'
                generated,domains=filtered_menu(table,bins,deadline=deadline,
                                                collar_limit=collar_limit,cache_dir=menu_cache)
            else:
                raw=[]
                for _,ring in table.enumerate(deadline):
                    generated+=1
                    if collar_limit and generated>collar_limit:
                        raise TimeoutError('facet collar count limit')
                    raw.append(ring)
                raw.sort(key=lambda ring:-len(ring))
                phase='common folds around facets'
                domains,_=diagram(raw,bins,sum(len(r)==5 for r in raw))
                del raw
            rows=pack(domains)
            del domains
            from collar_inventory import face_type
            required=set(inventory)-({'A'} if grouped_obliques else set())
            executor=ProcessPoolExecutor(workers) if workers>1 else nullcontext(None)
            with executor as pool:
                if required-{face_type(r['fans']) for r in rows}:
                    stream_exhausted=True
                elif implicit:
                    from implicit_profiles import assemble as implicit_assemble
                    phase='sewing implicit vertex stars'
                    sewing_start=monotonic()
                    result=implicit_assemble(rows,inventory,workers,node_limit,
                              binary=binary or build_gluer(),pool=pool,deadline=deadline,
                              grouped_obliques=grouped_obliques,detailed=detailed)
                    result['seconds']=monotonic()-sewing_start
                    record(result,pool)
                    stream_exhausted=True
                    if not result['exhausted']:
                        reason=result.get('reason','incomplete degree histograms')
                else:
                    stars,profiles=iter_star_profiles(table)
                    while True:
                        phase='vertex profiles'
                        amount=min(batch_size,profile_limit-profile_count) if profile_limit else batch_size
                        if amount==0:
                            if next(profiles,None) is not None:
                                raise TimeoutError('vertex profile count limit')
                            stream_exhausted=True
                            break
                        batch=list(islice(profiles,amount))
                        if not batch:
                            stream_exhausted=True
                            break
                        offset=profile_count
                        profile_count+=len(batch)
                        phase='matching vertex profiles and facet collars'
                        masks,batch_trace=support(rows,stars,batch,inventory,grouped_obliques=grouped_obliques)
                        # Each bit describes an independent profile. Batches which have already
                        # reached their fixed point have the same final counts at subsequent rounds.
                        if not trace:
                            trace=list(batch_trace)
                        else:
                            trace=[tuple(a+b for a,b in zip(trace[min(j,len(trace)-1)],
                                                            batch_trace[min(j,len(batch_trace)-1)]))
                                   for j in range(max(len(trace),len(batch_trace)))]
                        phase='sewing'
                        result=assemble(rows,masks,stars,batch,inventory,workers,node_limit,pool=pool,
                                         binary=binary,offset=offset,deadline=deadline,detailed=detailed,
                                         grouped_obliques=grouped_obliques)
                        record(result,pool)
    except TimeoutError as error:
        reason=f"{phase}: {error}"
    # Keep the faces of a discovered map even when a deadline interrupts certification.
    for key in discovered.keys()-maps.keys():
        maps[key]=dict(**discovered[key],decision=dict(status='unknown',stage='metric decision pending'))
    verdicts=Counter(x['decision']['status'] for x in maps.values())
    sewing_done=stream_exhausted and not open_profiles
    if reason is None and not sewing_done:reason='per-root gluing node limit'
    if reason is None and verdicts['unknown']:reason='undecided metric'
    sewing=dict(**sewing_counts,exhausted=sewing_done,cases=cases,seconds=round(sewing_seconds,3))
    return dict(inventory=inventory,vertices=v,workers=workers,grouped_obliques=grouped_obliques,
                fold_bins=bins,per_root_limit=node_limit,per_map_metric_ms=metric_ms,star_words=stars,
                implicit_profiles=implicit,vertex_profiles=None if implicit else profile_count,initial_collars=generated,fold_compatible_collars=len(rows),
                support_trace=trace,sewing=sewing,candidate_maps=len(discovered),
                closed_types=verdicts['realized'],open_metrics=verdicts['unknown'],
                exhausted=reason is None,open_reason=reason,maps=[maps[k] for k in sorted(maps)],
                seconds=round(monotonic()-start,3))


if __name__=='__main__':
    import sys
    if '--all' in sys.argv[1:]:
        from whole_pass import main
        raise SystemExit(main(sys.argv[1:]))
    cli=ArgumentParser(description=__doc__)
    for k in WORDS:
        cli.add_argument('--'+k,type=int,default=0)
    cli.add_argument('--workers',type=int,default=4)
    cli.add_argument('--bins',type=int,default=64)
    cli.add_argument('--node-limit',type=int,default=300000)
    cli.add_argument('--metric-ms',type=int,default=30000)
    cli.add_argument('--output',type=Path)
    a=cli.parse_args()
    if min(getattr(a,k) for k in WORDS)<0 or a.Z<1 or a.bins<2 or a.workers<1 or a.node_limit<1 or a.metric_ms<0:
        cli.error('choose nonnegative face counts with Z present, positive search limits and at least two fold cells')
    inventory={k:getattr(a,k) for k in WORDS if getattr(a,k)}
    name='-'.join(k+str(n) for k,n in inventory.items())
    path=a.output or ROOT/'output/z-universal'/f'star-census-{name}.json'
    result=census(inventory,a.workers,a.bins,a.node_limit,a.metric_ms)
    path.parent.mkdir(parents=True,exist_ok=True)
    with NamedTemporaryFile('w',dir=path.parent,delete=False) as f:
        json.dump(result,f,separators=(',',':'))
        f.write('\n')
    Path(f.name).replace(path)
    print(f"{result['closed_types']} PP types; exhausted={result['exhausted']}; "
          f"{result.get('seconds',0)} seconds. {path}",flush=True)
    raise SystemExit(0 if result['exhausted'] else 2)
