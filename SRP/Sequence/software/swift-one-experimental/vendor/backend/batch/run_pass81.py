"""Give every pass-81 face list one turn in the public enumerator."""
import argparse
from collections import Counter
import fcntl
import json
import math
from pathlib import Path
import signal
import subprocess
import sys


ENGINE = Path(__file__).resolve().parents[1]
CASES = tuple(f'C{number}' for number in range(1, 59))


def read_outcome(directory, code, result_name="result.json"):
    if code == 130 or code in (-signal.SIGINT, -signal.SIGTERM):
        return dict(status='interrupted', accepted_count=None)
    if code not in (0, 3):
        raise ValueError(f'Engine exited with code {code}')
    result = json.loads((directory / result_name).read_text())
    complete = code == 0
    count = result['accepted_count']
    found = result['found_count']
    if (result['global_search_complete'] is not complete or type(found) is not int or found < 0
            or (complete and (type(count) is not int or count != found))
            or (not complete and count is not None)):
        raise ValueError('Engine result and exit status disagree')
    expected = ('complete' if found else 'empty') if complete else 'open'
    if result['status'] != expected:
        raise ValueError('Engine count and status disagree')
    return dict(status=expected, accepted_count=count, found_count=found,
                route=result.get('solver_route'), elapsed_search_seconds=result.get('elapsed_search_seconds'),
                reason=result.get('reason'))


def sweep(out, workers, seconds, cases=CASES, identity=None, solver=None, result_name="result.json"):
    identity = {'pass_number': 81} if identity is None else identity
    summary = out / 'summary.json'
    if summary.exists():
        previous = json.loads(summary.read_text())
        if any(previous.get(k) != v for k, v in identity.items()) or set(previous['cases']) != set(cases):
            raise ValueError('Unrecognized batch summary')
        rows = previous['cases']
    else:
        rows = {case: dict(status='pending', accepted_count=None) for case in cases}

    def publish(state, active_case=None):
        payload = dict(**identity, state=state, active_case=active_case, workers=workers,
                       seconds_per_case=seconds, cases=rows)
        tmp = summary.with_suffix('.tmp')
        tmp.write_text(json.dumps(payload, indent=2) + '\n')
        tmp.replace(summary)

    child = None
    stop_signal = None

    def stop(signum, frame):
        nonlocal stop_signal
        if stop_signal is None:
            stop_signal = signum

    handlers = {sig: signal.signal(sig, stop) for sig in (signal.SIGINT, signal.SIGTERM)}
    try:
        for case in cases:
            if stop_signal is not None:
                break
            directory = out / case
            command = [sys.executable, '-B', str(solver or ENGINE / 'folder.py'), '--input',
                       str(ENGINE / 'examples' / f'{case}.json'), '--out', str(directory),
                       '--workers', str(workers), '--seconds', str(seconds)]
            resume = (directory / 'manifest.json').is_file()
            if resume:
                command.append('--resume')
            print(f'\n[{case}/{cases[-1]}] {"Resuming" if resume else "Starting"} {directory}', flush=True)
            publish('running', case)
            try:
                child = subprocess.Popen(command, start_new_session=True)
                forwarded = False
                while True:
                    # Let folder.py finish creating a resumable directory before
                    # asking it to shut down its own worker groups.
                    if stop_signal and not forwarded and (directory / 'manifest.json').is_file():
                        child.terminate()
                        forwarded = True
                    try:
                        code = child.wait(timeout=1)
                        break
                    except subprocess.TimeoutExpired:
                        continue
                child = None
                row = read_outcome(directory, code, result_name)
            except (OSError, ValueError, KeyError, TypeError) as error:
                row = dict(status='error', accepted_count=None, reason=str(error))
            rows[case] = row
            publish('running')
            total = row['accepted_count'] if row['accepted_count'] is not None else 'unknown'
            print(f"{case}  {row['status'].upper()}  total {total}", flush=True)
            if row['status'] == 'interrupted':
                stop_signal = stop_signal or signal.SIGINT
                break
    finally:
        if child is not None and child.poll() is None:
            child.terminate()
            child.wait()
        for sig, handler in handlers.items():
            signal.signal(sig, handler)
    publish('interrupted' if stop_signal else 'finished')
    print(' | '.join(f'{status}: {n}' for status, n in sorted(
        Counter(row['status'] for row in rows.values()).items())), flush=True)
    print(f'Summary: {summary}', flush=True)
    if stop_signal:
        return 128 + stop_signal
    if any(row['status'] == 'error' for row in rows.values()):
        return 2
    return 3 if any(row['status'] == 'open' for row in rows.values()) else 0


def main(cases=CASES, batch_name='pass81', identity=None, verify_inputs=None, description=__doc__, solver=None, result_name="result.json"):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--out', type=Path, default=ENGINE / 'runs' / batch_name,
                        help=f'empty or previously created batch directory (default: runs/{batch_name})')
    parser.add_argument('--workers', type=int, default=4, help='workers for the active body')
    parser.add_argument('--seconds', type=float, default=600,
                        help='soft wall allowance per body per sweep (default: 600; 0: unlimited)')
    args = parser.parse_args()
    if args.workers < 1 or not math.isfinite(args.seconds) or args.seconds < 0:
        parser.error('Choose a positive worker count and a finite nonnegative allowance')
    out = args.out.resolve()
    try:
        missing = [case for case in cases if not (ENGINE / 'examples' / f'{case}.json').is_file()]
        if missing:
            raise ValueError('Missing face lists: ' + ', '.join(missing))
        if verify_inputs is not None:
            verify_inputs(ENGINE / 'examples')
        if out == ENGINE or any(out.is_relative_to(ENGINE / sub) for sub in ('examples','software','batch')):
            raise ValueError('Choose an output directory outside the engine sources')
        out.mkdir(parents=True, exist_ok=True)
        lock = out / f'.{batch_name}.lock'
        if any(out.iterdir()) and not lock.is_file():
            raise ValueError('Choose an empty batch directory or one created by this wrapper')
        with lock.open('a+') as handle:
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise ValueError('Another batch is already running in this directory') from None
            return sweep(out, args.workers, args.seconds, cases, identity, solver, result_name)
    except (OSError, KeyError, ValueError) as error:
        parser.exit(2, f'{error}\n')


if __name__ == '__main__':
    raise SystemExit(main())
