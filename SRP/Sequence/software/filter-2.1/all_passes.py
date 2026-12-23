"""Apply Filter to a verified nine-pass Census. Workers run locally unless --extra is supplied."""
import argparse
from contextlib import closing
from pathlib import Path
import re
import signal
import sqlite3
import sys
import uuid

import catalogue as cat
from cluster import Cluster, DEFAULTS
import ledger
import pipeline

ROOT = cat.ROOT.parents[1]
CENSUS = ROOT/'output/census-2.0'
DEST = ROOT/'output/filter-2.1'
PASSES = (11,9,7,10,8,6,5,4,3)

# Same full permutations as the reference scans. These specify cost order only.
ORDERS = {
    10: 'gram bins256 rank stars propagation linear psd bins1024'.split(),
    6: 'gram bins256 stars rank psd bins1024 linear propagation'.split(),
    5: 'gram bins256 stars rank linear propagation bins1024 psd'.split()
}


def machines(args):
    if args.workers < 0:
        raise ValueError('Use a nonnegative worker limit')
    specs = {'local': dict(DEFAULTS['local'], workers=args.workers)}
    if args.extra:
        extra = cat.read(args.extra)
        if not isinstance(extra, dict):
            raise ValueError('Provide a JSON object mapping host labels to worker settings')
        for name, spec in extra.items():
            if (not re.fullmatch('[a-zA-Z0-9_-]+', name) or name in DEFAULTS
                    or not isinstance(spec, dict) or not isinstance(spec.get('host'), str)
                    or not spec['host'] or spec['host'].startswith('-')
                    or set(spec)-{'host','workers','key','python','existing'}):
                raise ValueError(f'Invalid extra host {name}')
            specs[name] = spec
    if args.hosts is not None:
        names = args.hosts.split(',')
        if 'local' not in names or not set(names) <= specs.keys() or len(set(names)) != len(names):
            raise ValueError('Include local and optionally labels from --extra, once each')
        specs = {name: specs[name] for name in names}
    return specs


def inventory(source):
    completed = cat.read(source/'complete.json')
    run = cat.read(source/'run.json')
    if (run['run_id'] != completed['run_id'] or run['plan'] != completed['plan']
            or tuple(n for n in run['plan'] if n != 'ambient') != PASSES):
        raise ValueError('Need one completed Census in the nine-pass order')
    inputs = {}
    for n in PASSES:
        part = f'pass-{n:02}'
        inputs[part] = cat.bind(source/part, n)
        if inputs[part]['receipt_sha256'] != completed['receipts'][part]:
            raise ValueError(f'Changed receipt for {part}')
    return dict(sequence='1.1', filter=cat.VERSION, files=cat.sources(), passes=list(PASSES),
                inputs=inputs, census=run['run_id'], orders={str(k):v for k,v in ORDERS.items()})


def status(out):
    if not (out/'selection.json').exists():
        raise ValueError('No selection journal at '+str(out))
    for n in PASSES:
        path = out/f'pass-{n:02}'/'filter.sqlite'
        if not path.exists():
            print(n, 'not started')
            continue
        with closing(sqlite3.connect(path.as_uri()+'?mode=ro', uri=True)) as db:
            info = ledger.status(db)
            for stage, s in info['stages'].items():
                print(f"{n}{stage} {s['processed']:,}/{s['parents']:,} processed, "
                      f"{s['retained']:,} kept, {'published' if s['published'] else 'in progress'}")
                owners = db.execute('SELECT producer,sum(stop-first) FROM chunks '
                                    'WHERE stage=? GROUP BY producer', (stage,))
                for producer, count in owners:
                    print(f"  {producer}  {count:,} maps")
                if not s['published'] and s['processed']:
                    remaining = s['parents'] - s['processed']
                    hours = s['seconds'] * remaining / s['processed'] / 3600
                    print(f"  {s['maps_per_second']} maps/s, estimated {hours:.2f} h left in this stage")
    print('All nine verified' if (out/'complete.json').exists() else 'Run incomplete')


def one_pass(n, source, out, group=None):
    folder = out/f'pass-{n:02}'
    options = argparse.Namespace(n=n, input=source, output=folder, workers=1, through='FDE',
                                 order=ORDERS.get(n), status=False, tune=0, replay=None,
                                 cluster=group, verify=group is None, resume=False)
    if group is not None:
        if cat.sources() != group.hashes:
            raise ValueError('Source changed while the worker pool was active')
        options.resume = (folder/'filter.sqlite').is_file()
        pipeline.run(options)
        options.resume = False
        options.verify = True
    # Verify the ordered catalogues, every corresponding decision and both hashes.
    pipeline.run(options)
    summary = cat.read(folder/'summary.json')
    if not summary['complete']:
        raise ValueError(f'Incomplete pass {n}')
    with closing(sqlite3.connect((folder/'filter.sqlite').as_uri()+'?mode=ro', uri=True)) as db:
        counts = list(db.execute('SELECT stage,producer,sum(stop-first) FROM chunks '
                                 'GROUP BY stage,producer ORDER BY stage,producer'))
    return dict(run_id=summary['run_id'], summary_sha256=cat.sha(folder/'summary.json'),
                counts={s:r['retained'] for s,r in summary['stages'].items()},
                by_session_and_host=[list(row) for row in counts])


def finish(out, results, verify=False):
    totals = {s:sum(p['counts'][s] for p in results.values()) for s in ('F','FE','FDE')}
    receipt = dict(selection=cat.sha(out/'selection.json'), reports=results, totals=totals)
    if verify:
        if receipt != cat.read(out/'complete.json'):
            raise ValueError('Nine-pass report changed')
    else:
        cat.save(out/'complete.json',receipt)
    print('All nine passes verified.', totals)


def run(args):
    out = args.output.expanduser().resolve()
    if args.status:
        return status(out)
    src = args.input.expanduser().resolve()
    if src == out or out.is_relative_to(src) or src.is_relative_to(out):
        raise ValueError('Keep the Census and Filter roots separate')
    if args.verify or args.resume:
        if not (out/'selection.json').exists():
            raise ValueError('No existing Sequence 1.1 run in this directory')
    else:
        if out.exists() and any(out.iterdir()):
            raise ValueError(f'{out} is not empty. Choose a new output or use --resume.')
        out.mkdir(exist_ok=True, parents=True)
    with pipeline.lock(out/'sequence.lock', args.verify):
        print('Checking the nine Census receipts and input files before dispatch.', flush=True)
        selection = inventory(src)
        if args.resume or args.verify:
            if cat.read(out/'selection.json') != selection:
                raise ValueError('Census, code or stage order changed')
        else:
            if (out/'selection.json').exists():
                raise ValueError('Another coordinator already initialized this run')
            cat.save(out/'selection.json', selection)
        if args.verify or (out/'complete.json').exists():
            return finish(out,{str(n):one_pass(n,src,out) for n in PASSES},verify=True)
        sid = uuid.uuid4().hex
        print('Output:', out, 'session:', sid, flush=True)
        with Cluster(machines(args),args.require_all,sid) as group:
            if group.hashes != selection['files']:
                raise ValueError('Source changed during startup')
            cat.save(out/f'hosts-{sid}.json',dict(session=sid, machines=group.manifest()))
            results = {str(n):one_pass(n,src,out,group) for n in PASSES}
            if cat.sources() != selection['files']:
                raise ValueError('Source changed during scan')
            finish(out,results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=CENSUS)
    parser.add_argument('--output', type=Path, default=DEST)
    parser.add_argument('--workers', type=int, default=0, help='local worker limit (0 uses available CPUs)')
    parser.add_argument('--hosts', help='comma-separated subset of local and --extra labels, including local')
    parser.add_argument('--extra', type=Path, help='JSON mapping of additional SSH workers')
    parser.add_argument('--require-all',action='store_true',help='stop on loss of any host')
    mode = parser.add_mutually_exclusive_group()
    for flag in ('resume','status','verify'):
        mode.add_argument('--'+flag, action='store_true')
    def interrupt(*_):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM,interrupt)
    try:
        run(parser.parse_args())
    except KeyboardInterrupt:
        parser.exit(130,'Interrupted. Resume the committed work with --resume.\n')
    except (OSError, KeyError, ValueError, RuntimeError, sqlite3.Error, ImportError) as exc:
        parser.exit(1,f'Filter stopped: {exc}\n')


if __name__ == '__main__':
    main()
