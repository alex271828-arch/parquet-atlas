"""Reprove the reductions for the even passes using the larger alphabet."""

import argparse
import fcntl
import json
from pathlib import Path
import sqlite3
from time import monotonic

from run import audit_domain, bind, configuration, prove, sha


def complete_output(folder, mark):
    """Check the source and domain bindings of the current odd-pass reports."""
    summary = json.loads((folder / 'summary.json').read_text())
    cfg = json.loads((folder / 'marked-configuration.json').read_text())
    menu = audit_domain(mark)['retained']
    if cfg != configuration(mark, cfg['depth'], menu):
        raise ValueError(f'pass {mark} uses a different solver or alphabet')
    rel = Path('proof') / f'n{mark}' / 'result.json'
    raw = (folder / rel).read_bytes()
    results = json.loads(raw)
    if (summary['visibility'] != 'nonempty closed kernel'
            or not summary['enumeration_exhausted'] or summary['pass_number'] != mark
            or summary['proof_report'] != str(rel)
            or sha(raw) != summary['proof_report_sha256']
            or results['source_sha256'] != cfg['proof_source_sha256']
            or results['plan']['n'] != mark
            or results['status'] != 'exhausted-provisional'
            or not results['bodies'] or len(results['bodies']) != results['count']
            or summary['candidates'] != results['count']
            or sha((folder / 'candidates.jsonl').read_bytes()) != summary['catalogue_sha256']):
        raise ValueError(f'incomplete or unbound proof for {mark}')
    return results, dict(proof_report_sha256=sha(raw), catalogue_sha256=summary['catalogue_sha256'])


def execute(pass7, pass9, output, workers):
    start = monotonic()
    inputs, bindings = {}, {}
    for k, folder in ((7, pass7), (9, pass9)):
        inputs[k], bindings[str(k)] = complete_output(folder, k)
    domains = {n: audit_domain(n) for n in (8, 10)}
    # The proof for maximum 10 also covers the smaller alphabet at 8.
    # Check containment explicitly after both independent domain reductions.
    menu = domains[10]['retained']
    if not set(domains[8]['retained']).issubset(menu):
        raise ValueError('the maximum-10 alphabet does not cover maximum 8')
    depths = {'7': 44, '9': 46}
    cfg = dict(configuration(10, depths, menu), inputs=bindings, purpose='odd marks in even passes')
    mode = bind(output, cfg)
    summary = dict(method='odd marks in the full even-pass domains', checkpoint_mode=mode,
                   run_state='running', enumeration_exhausted=False, provisional=True,
                   inputs=bindings, proof_source_sha256=cfg['proof_source_sha256'],
                   domains={}, proofs={}, excluded_sizes={})
    path = output / 'summary.json'
    prove.save(path, summary)
    for n, data in domains.items():
        dest = output / f'link-domain-{n}.json'
        prove.save(dest, data)
        summary['domains'][str(n)] = dict(file=dest.name, sha256=sha(dest.read_bytes()),
                                         retained_count=data['retained_count'])

    for mark in (7, 9):
        # Repeating the entire interval cover here is essential. Checking
        # only the links incident to the odd mark does not constrain its caps.
        finished = prove.run(mark, output / 'proof', workers, depths[str(mark)], menu)
        rel = Path('proof') / f'n{mark}' / 'result.json'
        raw = (output / rel).read_bytes()
        result = json.loads(raw)
        if (result['source_sha256'] != cfg['proof_source_sha256']
                or result['plan']['n'] != mark):
            raise ValueError(f'ambient proof binding mismatch for {mark}')
        summary['proofs'][str(mark)] = dict(proof_report=str(rel), proof_report_sha256=sha(raw))
        if not finished or result['status'] != 'exhausted-provisional':
            summary.update(run_state='open', wall_seconds=monotonic()-start)
            prove.save(path, summary)
            return summary
        if (result['bodies'] != inputs[mark]['bodies']
                or any(max(map(len, item['faces'])) != mark for item in result['bodies'])):
            raise ValueError(f'ambient proof at {mark} leaves extra possibilities')
        summary['proofs'][str(mark)]['map_count'] = result['count']
        prove.save(path, summary)

    summary.update(run_state='complete', enumeration_exhausted=True,
                   excluded_sizes={'8': [7], '10': [7, 9]}, wall_seconds=monotonic()-start)
    prove.save(path, summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pass7', type=Path, required=True)
    parser.add_argument('--pass9', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('workers must be positive')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    try:
        with (output / 'marked.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            status = execute(args.pass7, args.pass9, output, args.workers)
    except (OSError, KeyError, ValueError, ArithmeticError, sqlite3.Error) as exc:
        parser.exit(2, f'ambient verification failed: {exc}\n')
    print(json.dumps(status, indent=2))
    return 0 if status['enumeration_exhausted'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
