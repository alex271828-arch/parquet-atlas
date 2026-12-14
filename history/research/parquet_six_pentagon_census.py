"""Enumerate the remaining six-pentagon types after the marked P and Z passes.

The default sweep covers orders 21 through 42. Each order uses its refined
profile, or the conservative all-orders profile if available. A node budget
is per inventory. Every limited inventory or undecided geometry stays open.
Rerunning the same command reuses completed, input-matched inventories.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

from parquet_az345_filter import filter_map
from parquet_az345_resolve import resolve
from parquet_decode_host import fingerprint, project_code
from parquet_host_geometry import realize
from parquet_site_hull_catalogue import load_catalogue
from parquet_six_pentagon_fill import DEG, WORDS_SORT, default_profile, store


def read_map(line):
    faces = []
    for token in line.split():
        word, *ring = map(int, token.split(','))
        labels = WORDS_SORT[word]
        if len(ring) != len(labels):
            raise ValueError('Wrong number of corners in a map record')
        faces.append((tuple(ring), tuple(labels)))
    return faces


def geometry(faces, degrees, uid, milliseconds):
    result = filter_map(dict(id=uid, faces=faces))
    if result['status'] in ('reject_length', 'reject_gram'):
        return dict(status='excluded', method=result['status'], evidence=result)
    if result['status'] == 'advance':
        if result['length_dimension']==1:
            from parquet_six_pentagon_halfturn_folds import exclude
            proof=exclude(faces)
            if proof:
                return dict(status='excluded',method='half-turn and trapezoid fold intervals',evidence=proof)
        answer = resolve(result, 128, milliseconds, True)
        if answer['status'] != 'open':
            return answer
        if milliseconds:
            return dict(status='pending', method=answer['method'], reason=answer.get('reason','open'))
    # Handles an undecided length LP as well as a solver-level unknown.
    return realize(degrees, timeout_ms=milliseconds or None)


def inventory_verdicts(folder, summary, known, milliseconds):
    if not all(r['scope']=='residual' for r in summary['results']):
        raise ValueError('Expected a residual census')
    records = {}
    copies = Counter()
    uids = {}
    for row in summary['results']:
        if row['status'] not in ('exhausted','limited'):
            raise ValueError('Unknown inventory status')
        path = folder / row['maps_file']
        digest = sha256()
        count = 0
        with path.open('rb') as stream:
            for line in stream:
                digest.update(line)
                count += 1
                fs = read_map(line.decode('ascii'))
                degrees = [(v, tuple(DEG[a] for a in w)) for v,w in fs]
                code = project_code(degrees)
                copies[code] += 1
                if code in records:
                    continue
                uid = fingerprint(code)
                if uid in uids and uids[uid] != code:
                    raise ArithmeticError('Map fingerprint collision')
                uids[uid] = code
                result = (dict(status='archived') if code in known
                          else geometry(fs, degrees, uid, milliseconds))
                records[code] = dict(id=uid, faces=fs, **{k:v for k,v in result.items() if k!='id'})
        if digest.hexdigest()!=row['maps_sha256'] or count!=row['closed_angular_maps']:
            raise ValueError(f'Map export integrity check failed for {path}')
    return [row | dict(rooted_copies=copies[code]) for code,row in records.items()]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--orders',type=int,nargs='+',default=list(range(21,43)))
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--nodes',type=int,default=0)
    parser.add_argument('--batched',action='store_true',help='share disk prefixes across up to 64 compatible inventories')
    parser.add_argument('--geometry-ms',type=int,default=0,help='per polynomial decision; zero for unlimited')
    parser.add_argument('--work',type=Path,required=True)
    args = parser.parse_args()
    if (args.geometry_ms<0 or args.nodes<0 or args.workers<1 or len(set(args.orders))!=len(args.orders)
            or not all(21<=n<=42 for n in args.orders)):
        parser.error('need distinct orders in 21..42 and valid resource limits')
    catalogue = load_catalogue(6)
    known = {project_code(fs):uid for uid,fs in catalogue.items()}
    if len(known)!=142:
        raise ValueError('Known map count changed; review the marked-pentagon classification')
    counts = Counter(len({v for ring,_ in faces for v in ring}) for faces in catalogue.values())
    fill = Path(__file__).with_name('parquet_six_pentagon_batched.py' if args.batched else 'parquet_six_pentagon_fill.py')
    results = []
    for n in args.orders:
        folder = args.work / (f'batch-v{n}' if args.batched else f'v{n}')
        command=[sys.executable,str(fill),'--order',str(n),'--work',str(folder),
                 '--workers',str(args.workers),'--nodes',str(args.nodes)]
        if args.batched:command.extend(['--profiles',str(default_profile(n))])
        subprocess.run(command,check=True)
        report = json.loads((folder/'summary.json').read_text())
        if args.batched:
            if report['z_restriction'] is not None:
                raise ValueError('All trapezoid counts are required')
            covered=[tuple(inv) for r in report['results'] for inv in r['inventories']]
            if len(covered)!=len(set(covered)):raise ValueError('Overlapping inventory groups')
            inventory_count=len(covered)
            report['results']=[r|dict(scope='residual',closed_angular_maps=r['maps']) for r in report['results']]
        else:
            inventory_count=len(report['results'])
        maps = inventory_verdicts(folder,report,known,args.geometry_ms)
        inv = report['results']
        complete = all(r['status']=='exhausted' for r in inv) and all(
            m['status'] in ('archived','excluded','realized') for m in maps)
        result = dict(vertices=n,inventories=inventory_count,work_units=len(inv),
                      limited=sum(r['status']=='limited' for r in inv),
                      nodes=sum(r['nodes'] for r in inv),rooted=sum(r['closed_angular_maps'] for r in inv),
                      maps=maps,known_types=counts[n],additional_proved=sum(m['status']=='realized' for m in maps),
                      complete=complete,profile_sha256=report['profile_sha256'])
        results.append(result)
        store(args.work/'classification.json',dict(requested_orders=args.orders,orders=results,
              six_pentagon_classification_complete=(all(r['complete'] for r in results)
                and {r['vertices'] for r in results}==set(range(21,43)))))
        print(json.dumps({k:v for k,v in result.items() if k!='maps'}),flush=True)


if __name__=='__main__':
    main()
