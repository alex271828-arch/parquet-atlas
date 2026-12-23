"""Filter a single verified run of SRP Census 2.0, in canonical parent order."""
import argparse
from contextlib import closing,contextmanager
import fcntl
import json
import os
from pathlib import Path
import signal
import sqlite3
import sys
import uuid

import catalogue as cat
from engine import STAGES
import ledger


def workers():
    return len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)


@contextmanager
def lock(path,readonly):
    with path.open('rb' if readonly else 'a+b') as f:
        try:
            fcntl.flock(f,(fcntl.LOCK_SH if readonly else fcntl.LOCK_EX)|fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f'Another job is writing {path.parent}') from None
        yield


def config(args,folder,manifest,out):
    sources=cat.sources()
    runtime=cat.runtime()
    options={stage:{} for stage in STAGES}
    if getattr(args, 'order', None):
        options['F'] = dict(order=args.order)
    if args.tune:
        from tuning import tune
        print(f'Profiling up to {args.tune:,} training and {args.tune:,} validation maps')
        measurements=tune(folder/'candidates.jsonl',manifest,args.tune,args.workers)
        options['F']={'order':measurements['order']}
        cat.save(out/'tuning.json',measurements)
        print('F order', ' '.join(measurements['order']))
    return dict(version=cat.VERSION,run_id=str(uuid.uuid4()),source=manifest,
                tuning_sha256=cat.sha(out/'tuning.json') if args.tune else None,
                options=options,files=sources,runtime=runtime)


def summary(db,out,verify=False):
    info=ledger.status(db)
    info['stages']={s:t for s,t in info['stages'].items() if t['published']}
    info['version']=cat.VERSION
    info['completed_through']=next((s for s in reversed(STAGES)
        if info['stages'].get(s,{}).get('published')),None)
    info['complete']=info['completed_through']=='FDE'
    if verify:
        if cat.read(out/'summary.json')!=info:
            raise ValueError('Published summary differs from journal')
    else:
        cat.save(out/'summary.json',info)
    return info


def execute(db,args,folder,out,manifest):
    audit=args.verify or args.replay
    cfg=ledger.settings(db)
    if (cfg['version']!=cat.VERSION or cfg['source']!=manifest or cfg['files']!=cat.sources()):
        raise ValueError('Code, Census run or catalogue changed. Use the matching input and release.')
    if not args.verify and cfg['runtime']!=cat.runtime():
        raise ValueError('Runtime mismatch. Resume or replay in the original environment.')
    if cfg['tuning_sha256'] and cfg['tuning_sha256']!=cat.sha(out/'tuning.json'):
        raise ValueError('Tuning report changed')
    n=args.n
    total,sha=manifest['records'],manifest['sha256']
    info=ledger.status(db)
    through=args.through
    if not through:
        through=next((s for s in reversed(STAGES) if
                     info['stages'].get(s,{}).get('published')),None) if audit else 'FDE'
    if not through:
        raise ValueError('No published stages to check')
    replays=expected=0
    for s in STAGES:
        source=ledger.parent(folder,out,n,s)
        if audit:
            status=info['stages'].get(s)
            if not status or not status['published'] or total!=status['parents']:
                raise ValueError(f'Incomplete or inconsistent {n}{s}')
            total,sha,reasons=ledger.publish(db,source,ledger.catalogue(out,n,s),n,s,sha,verify=True)
            if cat.read(out/f'{n}{s}.json')!=ledger.report(db,s,reasons):
                raise ValueError(f'Published report differs from journal for {n}{s}')
            if args.replay:
                count=ledger.replays(db,s,source,n,args.workers,args.replay)
                if args.replay=='all' and count!=status['excluded']:
                    raise ValueError('Incomplete exclusion replay')
                replays+=count
                expected+=status['excluded']
                print(f'{n}{s}  reproduced {count:,} exclusions')
            else:
                print(f'{n}{s}  verified {total:,} survivors')
        else:
            total,sha=ledger.run_stage(db,source,out,n,s,total,sha,args.workers,cfg['options'][s],
                                                 getattr(args,'cluster',None))
            if cat.sources()!=cfg['files']:
                raise ValueError('Filter source changed during the run')
            summary(db,out)
        if s==through:
            break
    if args.replay and replays!=(expected if args.replay=='all' else 1):
        raise ValueError('Expected exclusion not found')
    result=summary(db,out,verify=audit)
    if not audit:
        print(json.dumps(result,indent=2))


def run(args):
    if args.status:
        if not args.output:
            raise ValueError('Specify --output to inspect a Filter run')
        path=(args.output/'filter.sqlite').resolve()
        with closing(sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)) as db:
            data=ledger.status(db)
            if data['pass_number']!=args.n:
                raise ValueError('Wrong pass for this journal')
            print(json.dumps(data,indent=2))
        return
    if not args.input:
        raise ValueError('Use --input with the selected Census 2.0 run root or pass directory')
    folder=cat.resolve(args.input,args.n)
    manifest=cat.bind(folder,args.n)
    out=(args.output or Path('filter-runs')/manifest['run_id']/folder.name).resolve()
    if out==folder.parent or out.is_relative_to(folder) or folder.is_relative_to(out):
        raise ValueError('Keep Filter output separate from Census data')
    print(f'Pass {args.n}  {manifest["records"]:,} candidates  {out}')
    audit=bool(args.verify or args.replay)
    journal=out/'filter.sqlite'
    if args.resume or audit:
        if not journal.is_file():
            raise ValueError('No matching journal. Start with a clean output directory.')
    else:
        if out.exists() and any(p.name not in {'run.lock','tuning.json','tuning.tmp'}
                                and not p.name.startswith('.filter-init-') for p in out.iterdir()):
            raise ValueError('Output must be empty. Use --resume for the same run.')
        out.mkdir(parents=True,exist_ok=True)
    with lock(out/'run.lock',audit):
        if not (args.resume or audit):
            if journal.exists():
                raise ValueError('Journal already exists')
            cfg=config(args,folder,manifest,out)
            # Never expose a partially initialized database as resumable.
            pending=out/('.filter-init-'+cfg['run_id'])
            with closing(sqlite3.connect(pending)) as fresh:
                ledger.init(fresh,cfg)
            pending.replace(journal)
        with closing(sqlite3.connect(journal.as_uri()+('?mode=ro' if audit else '?mode=rwc'),uri=True)) as db:
            if not audit:
                db.execute('PRAGMA synchronous=NORMAL')
                db.execute('PRAGMA cache_size=-65536')
            try:
                execute(db,args,folder,out,manifest)
            except BaseException:
                db.rollback()
                raise


def main():
    p=argparse.ArgumentParser(prog='filter',description=__doc__)
    p.add_argument('--version', action='version',version='Universal SRP Filter '+cat.VERSION)
    p.add_argument('n',type=int,choices=range(3,12),metavar='N')
    p.add_argument('--input',type=Path,help='Census 2.0 run root or a verified pass directory')
    p.add_argument('--output',type=Path,help='directory for one Filter run on one pass')
    p.add_argument('--through',choices=STAGES,help='last stage to publish, default FDE')
    p.add_argument('--workers',type=int,default=workers())
    p.add_argument('--tune',type=int,default=0,metavar='K',help='profile K maps and validate the order on another K')
    group=p.add_mutually_exclusive_group()
    group.add_argument('--resume',action='store_true',help='continue the same Filter run')
    group.add_argument('--status',action='store_true',help='read progress from --output')
    group.add_argument('--verify',action='store_true',help='audit parent order, stage digests, labels and exclusions')
    group.add_argument('--replay',metavar='ID|all',help='reproduce a geometric rejection or all of them')
    args=p.parse_args()
    if args.workers<=0 or args.tune<0:
        p.error('Choose a positive worker count and a nonnegative sample size')
    if args.tune and (args.resume or args.status or args.verify or args.replay):
        p.error('--tune applies only at the start of a new run')
    if args.replay is not None and args.replay!='all' and (len(args.replay)!=64 or not set(args.replay)<=set('0123456789abcdef')):
        p.error('Choose an entire canonical ID or all')
    def stop(*_):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM,stop)
    try:
        run(args)
    except KeyboardInterrupt:
        p.exit(130,'Stopped. Committed batches are preserved.\n')
    except (OSError,KeyError,ValueError,RuntimeError,sqlite3.Error,ImportError) as exc:
        p.exit(1,f'Filter stopped: {exc}\n')


if __name__=='__main__':
    main()
