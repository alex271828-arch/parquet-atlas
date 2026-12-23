"""Regenerate marked-face candidates for maximum face size 7, 9, or 11."""

import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import sys
from time import monotonic

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
sys.path.insert(0, str(ROOT / 'geometry'))

import flint
from maps import canonical_record
import prove
from domain import audit_domain


def sha(data):
    return hashlib.sha256(data).hexdigest()


def source_files():
    files = [ROOT / 'domain.py', ROOT / 'run.py', ROOT.parent / 'maps.py']
    files.extend(sorted((ROOT / 'geometry').glob('*.py')))
    files.append(ROOT / 'ambient.py')
    return {str(p.relative_to(ROOT.parent)): sha(p.read_bytes()) for p in files}


def configuration(n, depth, menu):
    return dict(version='2.0', n=n, run_id=os.getenv('CENSUS_RUN_ID'), depth=depth, sources=source_files(),
                proof_source_sha256=prove.source_id(menu), python_flint=flint.__version__,
                flint=flint.__FLINT_VERSION__)


def bind(output, cfg):
    config = output / 'marked-configuration.json'
    if config.exists():
        if json.loads(config.read_text()) != cfg:
            raise ValueError('proof configuration changed; choose a new output directory')
        return 'resumed'
    if any(p.name != 'marked.lock' for p in output.iterdir()):
        raise ValueError('an output directory without a marked configuration must be empty')
    prove.save(config, cfg)
    return 'fresh'


def execute(n, output, workers, depth):
    start = monotonic()
    links = audit_domain(n)
    cfg = configuration(n, depth, links['retained'])
    mode = bind(output, cfg)
    status = dict(n=n, pass_number=n, method='marked-face geometric enumeration',
                  visibility='nonempty closed kernel', checkpoint_mode=mode,
                  enumeration_exhausted=False, provisional=True)
    prove.save(output / 'summary.json', dict(status, run_state='running'))
    prove.save(output / 'link-domain.json', links)
    proof_work = output / 'proof'
    complete = prove.run(n, proof_work, workers, depth, links['retained'])
    report_path = proof_work / f'n{n}' / 'result.json'
    report = json.loads(report_path.read_text())
    if report['source_sha256'] != cfg['proof_source_sha256'] or report['plan']['n'] != n:
        raise ValueError('proof report binding mismatch')
    with sqlite3.connect(report_path.with_name('coverage.sqlite')) as database:
        status['dyadic_intervals_recorded'] = database.execute('SELECT COUNT(*) FROM boxes').fetchone()[0]
    status.update(proof_report=str(report_path.relative_to(output)),
                  proof_report_sha256=sha(report_path.read_bytes()),
                  retained_vertex_links=links['retained_count'])
    catalogue = output / 'candidates.jsonl'
    if complete and report['status'] == 'exhausted-provisional':
        ids, rows = set(), []
        for item in report['bodies']:
            origin = dict(source='marked-face geometric enumeration', marked_face=n,
                          construction=item['name'], proof_source_sha256=cfg['proof_source_sha256'])
            if 'augmented_sides' in item:
                origin['augmented_sides'] = item['augmented_sides']
            if max(map(len, item['faces'])) != n:
                raise ValueError('exported construction outside the pass')
            row = canonical_record(item['faces'], origin)
            if row['candidate_id'] in ids:
                raise ValueError('isomorphic constructions reached the candidate export')
            ids.add(row['candidate_id'])
            rows.append(json.dumps(row, separators=(',', ':')) + '\n')
        if len(rows) != report['count']:
            raise ValueError('candidate export count mismatch')
        tmp = catalogue.with_suffix('.tmp')
        tmp.write_text(''.join(rows))
        os.replace(tmp, catalogue)
        status.update(run_state='complete', enumeration_exhausted=True,
                      count=len(rows), candidates=len(rows), candidate_count=len(rows),
                      catalogue_sha256=sha(catalogue.read_bytes()))
    else:
        catalogue.unlink(missing_ok=True)
        status.update(run_state='open', count=None)
    status['wall_seconds'] = monotonic() - start
    prove.save(output / 'summary.json', status)
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int, choices=(7, 9, 11))
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--depth', type=int, help='maximum dyadic subdivision depth')
    args = parser.parse_args()
    depth = args.depth if args.depth is not None else (44 if args.n == 7 else 46)
    if args.workers < 1 or depth < 8:
        parser.error('workers must be positive and depth must be at least 8')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    try:
        with (output / 'marked.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            status = execute(args.n, output, args.workers, depth)
    except (OSError, ValueError, ArithmeticError, sqlite3.Error) as exc:
        parser.exit(2, f'marked-face run did not produce a new complete export: {exc}\n')
    print(json.dumps(status, indent=2))
    return 0 if status['enumeration_exhausted'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
