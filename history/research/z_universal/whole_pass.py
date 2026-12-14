"""Run the vertex-star census over the entire alphabet, with one disjoint job per (T,R,A+Z,P)."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import resource
import sqlite3
from tempfile import NamedTemporaryFile
from time import monotonic, process_time

from face_budgets import inventories
from profile_gluing import build_gluer
from star_census import census, inventory_deadline

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SYMBOLS = 'TRAZP'


def partition(through, sample):
    # Every possible A/Z split shares the same angle totals as Z=2, A=U-2.
    groups = sorted((v,p,t,r,a+z) for v,(t,r,a,z,p) in inventories()
                    if v<=through and z==2)
    if sample is not None:
        groups = sorted(sorted(groups,key=lambda g:hashlib.sha256(
            ('pass-z-sample-1 '+group_key(g)).encode()).digest())[:sample])
    return groups


def group_key(g):
    return ','.join(map(str,g))


def code_digest():
    manifest = HERE/'whole_pass_sources.txt'
    h = hashlib.sha256(manifest.read_bytes())
    for name in manifest.read_text().splitlines():
        h.update((ROOT/name).read_bytes())
    return h.hexdigest()


def atomic_json(path,obj):
    with NamedTemporaryFile('w',dir=path.parent,delete=False) as f:
        json.dump(obj,f,indent=2)
        f.write('\n')
    Path(f.name).replace(path)


@contextmanager
def run_lock(folder):
    with (folder/'.lock').open('a') as lock:
        try:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit(f'A census is already writing {folder}')
        yield


def initialize(db,identity):
    with db:
        db.execute('CREATE TABLE IF NOT EXISTS identity (value TEXT NOT NULL)')
        db.execute('CREATE TABLE IF NOT EXISTS jobs (key TEXT PRIMARY KEY, done INTEGER NOT NULL, report TEXT NOT NULL)')
        db.execute('CREATE TABLE IF NOT EXISTS accepted (id TEXT PRIMARY KEY, job TEXT NOT NULL, body TEXT NOT NULL)')
        db.execute('CREATE TABLE IF NOT EXISTS screened (bins INTEGER PRIMARY KEY)')
        old = db.execute('SELECT value FROM identity').fetchone()
        encoded = json.dumps(identity,sort_keys=True)
        if old is None:
            db.execute('INSERT INTO identity VALUES (?)',(encoded,))
        elif old[0]!=encoded:
            raise SystemExit('The code or search domain differs from this ledger. Choose a fresh --work-dir.')


def screen(db,groups,bins,folder,deadline):
    """A required face needs at least one feasible complete angular neighborhood."""
    from collars import CollarTable
    from global_collar_cost import menu_class
    from global_inventory_filter import feature_list, supported
    if db.execute('SELECT 1 FROM screened WHERE bins=?',(bins,)).fetchone():
        return
    by_palette=defaultdict(list)
    for group in groups:
        _,p,t,r,u=group
        by_palette[menu_class((t,r,u-2,2,p))].append(group)
    report=json.dumps(dict(exhausted=True,closed_types=0,reason='a required face has no admissible collar'))
    with inventory_deadline(deadline):
        for jobs in by_palette.values():
            _,p,t,r,u=jobs[0]
            features=feature_list(CollarTable(dict(T=t,R=r,A=u-2,Z=2,P=p)),bins,folder)
            absent=[group_key(g) for g in jobs if not supported(*g,features)]
            with db:
                for key in absent:
                    if db.execute('SELECT 1 FROM accepted WHERE job=?',(key,)).fetchone():
                        raise ValueError('global angular screen would remove a certified map')
                    db.execute('INSERT OR REPLACE INTO jobs VALUES (?,1,?)',(key,report))
        with db:db.execute('INSERT INTO screened VALUES (?)',(bins,))


def cpu_seconds():
    children=resource.getrusage(resource.RUSAGE_CHILDREN)
    return process_time()+children.ru_utime+children.ru_stime


def run_group(group,config,binary,stop_at):
    _,p,t,r,u=group
    cpu_start=cpu_seconds()
    deadline=stop_at
    if config.job_seconds:
        local=monotonic()+config.job_seconds
        deadline=min(local,stop_at) if stop_at is not None else local
    result=census(dict(T=t,R=r,A=u-2,Z=2,P=p),1,config.bins,config.node_limit,config.metric_ms,
                  implicit=True,grouped_obliques=True,known_admissible=True,
                  binary=binary,deadline=deadline,collar_limit=config.collar_limit,detailed=False,
                  menu_cache=config.menu_cache)
    result['cpu_seconds']=round(cpu_seconds()-cpu_start,4)
    return group,result


def save(db,group,result):
    key=group_key(group)
    positives={}
    undecided=[]
    decisions=[]
    for row in result.pop('maps'):
        actual=Counter(f['type'] for f in row['faces'])
        v,p,t,r,u=group
        if (actual['P'],actual['T'],actual['R'],actual['A']+actual['Z'])!=(p,t,r,u) or actual['Z']<2:
            raise ValueError('candidate outside its assigned inventory')
        if len({vtx for f in row['faces'] for vtx in f['vertices']})!=v:
            raise ValueError('candidate has the wrong number of vertices')
        verdict=row['decision']['status']
        decisions.append((row['id'],verdict))
        if verdict=='realized':
            positives[row['id']]=row
        elif verdict=='unknown':
            undecided.append(row['id'])
        elif verdict!='excluded':
            raise ValueError('unrecognized metric verdict')
    if len(positives)!=result['closed_types'] or (result['exhausted'] and undecided):
        raise ValueError('inconsistent exhaustion report')
    result['unresolved_map_ids']=undecided
    result['map_verdicts_sha256']=hashlib.sha256(json.dumps(sorted(decisions),separators=(',',':')).encode()).hexdigest()
    with db:
        previous={k for k, in db.execute('SELECT id FROM accepted WHERE job=?',(key,))}
        if result['exhausted'] and not previous.issubset(positives):
            raise ValueError('a completed rerun lost a previously certified type')
        for k,body in positives.items():
            enc=json.dumps(body,separators=(',',':'))
            db.execute('INSERT OR IGNORE INTO accepted VALUES (?,?,?)',(k,key,enc))
            owner,stored=db.execute('SELECT job,body FROM accepted WHERE id=?',(k,)).fetchone()
            if owner!=key or json.loads(stored)['canonical_code']!=body['canonical_code']:
                raise ValueError('a canonical map occurred in two disjoint jobs')
        db.execute('INSERT OR REPLACE INTO jobs VALUES (?,?,?)',
                   (key,int(result['exhausted']),json.dumps(result,separators=(',',':'))))


def coverage(db,identity):
    sizes=dict(db.execute('SELECT done, count(*) FROM jobs GROUP BY done'))
    completed=sizes.get(1,0)
    remaining=identity['groups']-completed-sizes.get(0,0)
    return dict(**identity,completed_groups=completed,open_groups=sizes.get(0,0),
                unattempted_groups=remaining,exhausted=completed==identity['groups'],
                certified_types=db.execute('SELECT count(*) FROM accepted').fetchone()[0])


def export(db,folder,identity):
    summary=coverage(db,identity)
    reasons=Counter()
    for report, in db.execute('SELECT report FROM jobs WHERE done=0'):
        info=json.loads(report)
        reasons[info.get('open_reason') or info.get('reason') or 'incomplete']+=1
    summary['open_reasons']=dict(reasons)
    filename='catalogue.jsonl' if summary['exhausted'] else 'catalogue.partial.jsonl'
    with NamedTemporaryFile('w',dir=folder,delete=False) as out:
        for body, in db.execute('SELECT body FROM accepted ORDER BY id'):
            out.write(body+'\n')
    Path(out.name).replace(folder/filename)
    summary['catalogue']=filename
    atomic_json(folder/'summary.json',summary)
    if summary['exhausted']:
        (folder/'catalogue.partial.jsonl').unlink(missing_ok=True)
    return summary


def main(argv):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all',action='store_true',required=True)
    parser.add_argument('--through',type=int,default=60,help='restrict the scope to at most this many vertices')
    parser.add_argument('--sample',type=int,help='reproducible sample of groups for a timing experiment')
    parser.add_argument('--work-dir',type=Path,default=None)
    parser.add_argument('--workers',type=int,default=min(32,os.cpu_count() or 1))
    parser.add_argument('--hours',type=float,default=24,help='wall-clock budget for this invocation, 0 removes the deadline')
    parser.add_argument('--job-seconds',type=float,default=0,help='optional wall-clock limit per face-count group')
    parser.add_argument('--node-limit',type=int,default=0,help='optional gluing-state cap per root')
    parser.add_argument('--collar-limit',type=int,default=0,help='optional cap on generated face collars per group')
    parser.add_argument('--metric-ms',type=int,default=0,help='per-map geometry time limit; 0 allows an unbounded final decision')
    parser.add_argument('--bins',type=int,default=32)
    parser.add_argument('--status',action='store_true')
    parser.add_argument('--plan',action='store_true')
    parser.add_argument('--screen-only',action='store_true',help='apply the common angular test to the entire scope and export coverage')
    args=parser.parse_args(argv)
    if (not 4<=args.through<=60 or args.workers<1 or args.bins<2 or
        min(args.hours,args.job_seconds,args.node_limit,args.collar_limit,args.metric_ms)<0 or
        args.sample is not None and args.sample<1):
        parser.error('invalid domain, worker count or search budget')
    start=monotonic()
    groups=partition(args.through,args.sample)
    scope='full' if args.through==60 and args.sample is None else f'through-{args.through}'
    if args.sample is not None:scope+=f'-sample-{args.sample}'
    identity=dict(scope=scope,groups=len(groups),exact_face_inventories=sum(g[-1]-1 for g in groups),
                  group_order='V,P,T,R,A+Z',domain_sha256=hashlib.sha256(
                  '\n'.join(map(group_key,groups)).encode()).hexdigest(),source_sha256=code_digest())
    if args.plan:
        print(json.dumps(identity,indent=2));return 0
    folder=(args.work_dir or ROOT/'output'/'z-star-pass'/scope).resolve()
    ledger=folder/'census.sqlite'
    if args.status:
        if not ledger.is_file():
            print(json.dumps(dict(**identity,unattempted_groups=len(groups),certified_types=0,started=False)));return 0
        with sqlite3.connect(ledger.as_uri()+'?mode=ro',uri=True) as db:
            saved=json.loads(db.execute('SELECT value FROM identity').fetchone()[0])
            print(json.dumps(coverage(db,saved),indent=2));return 0
    folder.mkdir(parents=True,exist_ok=True)
    with run_lock(folder),sqlite3.connect(ledger) as db:
        args.menu_cache=folder/'angles'
        db.execute('PRAGMA journal_mode=WAL')
        initialize(db,identity)
        stop_at=start+3600*args.hours if args.hours else None
        try:
            screen(db,groups,args.bins,args.menu_cache,stop_at)
        except TimeoutError:
            pass  # Each completed palette was committed; all others remain eligible.
        known=dict(db.execute('SELECT key,done FROM jobs'))
        todo=[g for g in groups if group_key(g) not in known]
        todo.extend(g for g in groups if known.get(group_key(g))==0)
        if args.screen_only:todo=[]
        last=start
        binary=build_gluer(folder/'bin') if todo else None
        try:
            if todo:
                jobs=iter(todo);pending={}
                with ProcessPoolExecutor(min(args.workers,len(todo))) as pool:
                    while True:
                        while len(pending)<args.workers and (stop_at is None or monotonic()<stop_at):
                            g=next(jobs,None)
                            if g is None:break
                            pending[pool.submit(run_group,g,args,binary,stop_at)]=g
                        if not pending:break
                        done,_=wait(pending,timeout=2,return_when=FIRST_COMPLETED)
                        for f in done:
                            g=pending.pop(f)
                            k,result=f.result()
                            if k!=g:raise ValueError('wrong worker result')
                            save(db,g,result)
                        if monotonic()-last>=30:
                            s=coverage(db,identity)
                            print(f"{s['completed_groups']}/{len(groups)} groups exhausted "
                                  f"({100*s['completed_groups']/len(groups):.2f}%), "
                                  f"{s['open_groups']} open, {s['certified_types']} certified types",flush=True)
                            last=monotonic()
        finally:
            summary=export(db,folder,identity)
        print(f"{summary['completed_groups']}/{len(groups)} groups exhausted, "
              f"{summary['open_groups']} open, {summary['unattempted_groups']} unattempted, "
              f"{summary['certified_types']} certified types in {monotonic()-start:.1f}s. {folder}",flush=True)
        return 0 if summary['exhausted'] else 2
