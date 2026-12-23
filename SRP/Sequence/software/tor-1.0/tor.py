"""Tor 1.0. Enumerate unit regular face maps by a walk with at most two parameters."""
import argparse
from collections import Counter, deque
from contextlib import contextmanager
import fcntl
from hashlib import sha256
import json
import math
import multiprocessing as mp
from multiprocessing.connection import wait
import os
from pathlib import Path
import signal
import sys
from tempfile import NamedTemporaryFile
from time import monotonic

from pass_input import decode, read, select


ROOT = Path(__file__).resolve().parent
VERSION = '1.0'
STATUSES = ('EMPTY', 'COMPLETE', 'OPEN')


def check(condition, message):
    if not condition:
        raise ValueError(message)


def encode(value):
    return (json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False) + '\n').encode()


def digest(data):
    return sha256(data).hexdigest()


def manifest(selection):
    files = {}
    for directory, subdirs, filenames in os.walk(ROOT):
        subdirs[:] = [d for d in subdirs if not d.startswith('.') and d not in ('tests', '__pycache__', 'cases')]
        for name in filenames:
            path = Path(directory, name)
            if (name in ('tor', 'requirements.txt') or
                    path.suffix in ('.py', '.c', '.h', '.cpp', '.hpp', '.inc') and not name.startswith('test_')):
                files[str(path.relative_to(ROOT))] = digest(path.read_bytes())
    return dict(schema='srp-tor-batch-v1', version=VERSION, method='k-parameter-walk',
                selection=selection, source_sha256=digest(encode(files)))


def publish(path, data):
    """Replace a complete file atomically. A partial write never becomes a receipt."""
    if not isinstance(data, bytes):
        data = (json.dumps(data, indent=2, allow_nan=False) + '\n').encode()
    with NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        stream.write(data)
        pending = Path(stream.name)
    pending.replace(path)


@contextmanager
def locked(folder, create):
    if create:
        folder.mkdir(parents=True, exist_ok=True)
    with (folder/'.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if create:
            check(all(p.name == '.lock' for p in folder.iterdir()),
                  'Use an empty output directory or --resume')
        yield


def unresolved(reason):
    return dict(status='OPEN', k=None, reason=reason, realizations=[], certificate={})


def worker(pipe):
    """Keep the arithmetic libraries and native kernel loaded between maps."""
    os.setsid()
    from solver import prepare, solve
    prepare()  # Resolve the build cached by the parent before starting the clock.
    pipe.send(None)
    while True:
        try:
            request = pipe.recv()
        except EOFError:
            return
        if request is None:
            return
        faces, seconds = request
        start = monotonic()
        try:
            outcome = solve(faces, seconds)
        except TimeoutError:
            outcome = unresolved('time limit')
        except Exception as error:
            # A solver failure must never be promoted to a geometric decision.
            import traceback
            traceback.print_exc()
            outcome = unresolved(f'solver error: {type(error).__name__}: {error}')
        elapsed = monotonic() - start
        if elapsed > seconds and outcome['status'] != 'OPEN':
            outcome = unresolved('time limit')
        pipe.send((outcome, elapsed))


def stop(process):
    # The worker has its own session in case it is waiting on a native subprocess.
    if process.is_alive():
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:  # The worker may still be starting.
            process.kill()
    process.join()
    process.close()


def schedule(rows, workers, seconds):
    """Supervise independent workers. A stuck native call costs only its own map."""
    if not rows:
        return
    import solver
    solver.prepare()
    ctx = mp.get_context('spawn')
    pending = deque(rows)
    active = {}  # pipe -> (process, map, deadline), with map=None while importing

    def start_worker():
        pipe, remote = ctx.Pipe()
        process = ctx.Process(target=worker, args=(remote,))
        process.start()
        remote.close()
        active[pipe] = process, None, monotonic() + 120

    try:
        for _ in range(min(workers, len(pending))):
            start_worker()
        while active:
            limit = min(d for _, _, d in active.values())
            ready = wait(list(active), max(0., limit - monotonic()))
            expired = [p for p, (_, _, d) in active.items() if d <= monotonic() and p not in ready]
            for pipe in ready + expired:
                process, row, _ = active[pipe]
                try:
                    if pipe in expired:
                        raise TimeoutError()
                    message = pipe.recv()
                except (EOFError, ConnectionError, TimeoutError) as error:
                    stop(process)
                    del active[pipe]
                    pipe.close()
                    if row is None:
                        raise ValueError('Worker failed to load the walk engine') from error
                    reason = 'time limit' if isinstance(error, TimeoutError) else 'worker exited unexpectedly'
                    yield row, unresolved(reason), seconds
                    if len(pending) > sum(r is None for _, r, _ in active.values()):
                        start_worker()
                    continue
                if row is not None:
                    result, elapsed = message
                    yield row, result, elapsed
                if pending:
                    next_row = pending.popleft()
                    pipe.send((next_row['faces'], seconds))
                    # The solver controls its own budget. Allow a short margin for
                    # scheduling and returning the completed certificate to the parent.
                    active[pipe] = process, next_row, monotonic() + seconds + 0.05
                else:
                    pipe.send(None)
                    pipe.close()
                    del active[pipe]
                    process.join(0.1)
                    stop(process)
    finally:
        for pipe, (process, _, _) in active.items():
            pipe.close()
            stop(process)


def receipt(row, result, binding, elapsed, seconds, result_hash):
    case = row['case']
    status, k = result['status'], result['k']
    check(status in STATUSES and isinstance(result['reason'], str)
          and isinstance(result['realizations'], list) and isinstance(result['certificate'], dict)
          and (type(k) is int and 0 <= k <= 2 or k is None and status == 'OPEN')
          and math.isfinite(elapsed) and elapsed >= 0 and math.isfinite(seconds) and seconds > 0,
          f'{case} malformed walk result')
    count = None if status == 'OPEN' else len(result['realizations'])
    if status != 'OPEN':
        check((count > 0) == (status == 'COMPLETE') and result['certificate'],
              f'{case} inconsistent count or missing proof')
        proof = result['certificate']
        coverage = proof['coverage']
        check(coverage['unresolved'] == 0 and coverage['closed_cells'] > 0
              and len(proof['walk']['seeds']) == k
              and sum(proof['terminal_checks'].values()) == coverage['terminals'],
              f'{case} inconsistent walk or coverage counters')
    if status == 'COMPLETE':
        vertices = sorted({v for face in row['faces'] for v in face})
        previous = 0
        for model in result['realizations']:
            interior = model['interior_vertices']
            xyz = model['coordinates']
            check(model['proper_embedding'] is True and model['kernel_nonempty'] is True
                  and model['vertex_order'] == vertices and len(xyz) == len(vertices)
                  and all(len(p) == 3 and all(isinstance(a, str) and a for a in p) for p in xyz)
                  and len(interior) >= previous and len(set(interior)) == len(interior)
                  and set(interior).issubset(vertices), f'{case} invalid or out-of-order realization')
            previous = len(interior)
    return dict(case=case, candidate_id=row['candidate_id'], ordinal=row['ordinal'],
                input_sha256=row['input_sha256'], binding=binding,
                status=status, k=k, reason=result['reason'], accepted_count=count,
                seconds=seconds, elapsed=elapsed, result=f'cases/{case}/result.json',
                result_sha256=result_hash)


def commit(folder, row, result, binding, elapsed, seconds):
    data = encode(result)
    record = receipt(row, result, binding, elapsed, seconds, digest(data))
    path = folder/record['result']
    path.parent.mkdir(parents=True, exist_ok=True)
    current = path.parent/'receipt.json'
    # Only OPEN or unvisited maps may be rescheduled. A missing receipt means
    # the interrupted attempt must be repeated, even if result.json exists.
    current.unlink(missing_ok=True)
    publish(path, data)
    publish(current, record)
    return record


def load_records(folder, rows, binding, finished):
    records = {}
    for row in rows:
        case = row['case']
        path = folder/'cases'/case/'receipt.json'
        if finished or path.exists():
            record = read(path)
            data = (path.parent/'result.json').read_bytes()
            rebuilt = receipt(row, decode(data), binding, record['elapsed'], record['seconds'], digest(data))
            check(encode(record) == encode(rebuilt), f'{case} result or receipt changed')
            records[case] = rebuilt
    return records


def exports(rows, records, batch):
    selection = batch['selection']
    n = selection['pass_number']
    ledger = b''.join(encode(records[r['case']]) for r in rows)
    pending = b''.join(r['raw'] + b'\n' for r in rows if records[r['case']]['status'] == 'OPEN')
    counts = Counter(r['status'] for r in records.values())
    summary = dict(version=VERSION, state='finished', pass_number=n, selection=selection,
                   binding=digest(encode(batch)), selected_count=len(rows), processed_count=len(records),
                   full_pass=selection['full_pass'], complete=counts['OPEN'] == 0,
                   counts={s: counts[s] for s in STATUSES},
                   proper_realizations_on_decided_maps=sum(r['accepted_count'] or 0 for r in records.values()),
                   results_sha256=digest(ledger), open_sha256=digest(pending))
    return {f'{n}Tor.jsonl': ledger, f'{n}OPEN.jsonl': pending}, summary


def compare_proof(value):
    # Ignore timing metadata only. Compare the actual proof and exact models.
    if isinstance(value, dict):
        return {k: compare_proof(v) for k, v in value.items()
                if k not in ('elapsed', 'seconds', 'elapsed_seconds', 'wall_seconds', 'timings')}
    if isinstance(value, list):
        return list(map(compare_proof, value))
    return value


def audit(args, folder, rows, records, summary):
    name = 'replay' if args.replay else 'verification'
    path = folder/f'{name}.json'
    path.unlink(missing_ok=True)
    checked = 0
    if args.replay:
        decided = [r for r in rows if records[r['case']]['status'] != 'OPEN']
        for row, result, _ in schedule(decided, args.workers, args.seconds):
            case = row['case']
            expected = read(folder/records[case]['result'])
            # Round-trip to normalize integer vertex keys and tuples just as in
            # the original persisted JSON.
            check(encode(compare_proof(decode(encode(result)))) == encode(compare_proof(expected)),
                  f"{case} replay differs ({result['status']}, {result['reason']})")
            checked += 1
    publish(path, dict(summary, replayed=checked))
    print(f'{name} passed for {len(rows)} maps, {checked} decisions replayed')
    return 0


def run(args):
    rows, selection = select(args.n, args.input, args.stage, args.first, args.last, args.check_input)
    if args.check_input:
        print(json.dumps(selection, indent=2))
        return 0
    folder = args.output.expanduser().resolve()
    checking = args.verify or args.replay
    creating = not (checking or args.resume)
    batch = manifest(selection)
    binding = digest(encode(batch))
    with locked(folder, creating):
        if creating:
            publish(folder/'manifest.json', batch)
            records = {}
        else:
            check(encode(read(folder/'manifest.json')) == encode(batch), 'Code, input or selection changed')
            summary_path = folder/'summary.json'
            finished = summary_path.exists() and read(summary_path)['state'] == 'finished'
            check(finished or args.resume, 'Incomplete batch, use --resume')
            records = load_records(folder, rows, binding, finished)
            if finished:
                files, summary = exports(rows, records, batch)
                check(encode(read(summary_path)) == encode(summary) and
                      all((folder/name).read_bytes() == data for name, data in files.items()),
                      'Summary or published ledger changed')
                if checking:
                    return audit(args, folder, rows, records, summary)

        n = selection['pass_number']
        publish(folder/'summary.json', dict(state='running', binding=binding, pass_number=n))
        for name in ('verification.json', 'replay.json', f'{n}Tor.jsonl', f'{n}OPEN.jsonl'):
            (folder/name).unlink(missing_ok=True)
        pending = [r for r in rows if records.get(r['case'], {}).get('status', 'OPEN') == 'OPEN']
        for row, result, elapsed in schedule(pending, args.workers, args.seconds):
            case = row['case']
            records[case] = commit(folder, row, result, binding, elapsed, args.seconds)
            count = records[case]['accepted_count']
            detail = result['reason'] if count is None else f'{count} realizations'
            print(f"{case} {result['status']} k={result['k']} {detail} ({elapsed:.3f}s)", flush=True)
        files, summary = exports(rows, records, batch)
        for name, data in files.items():
            publish(folder/name, data)
        publish(folder/'summary.json', summary)
        print(f"Pass {n}, {len(rows)} maps, {summary['counts']}, "
              f"{summary['proper_realizations_on_decided_maps']} realizations on decided maps")
        return 0 if summary['complete'] else 3


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int, nargs='?', choices=range(3, 12), metavar='N',
                        help='pass number, required for a run root')
    parser.add_argument('--input', type=Path, required=True,
                        help='Census or Filter run, pass directory, published JSONL, or one map JSON')
    parser.add_argument('--stage', choices=('C', 'F', 'FE', 'FDE', 'PDE'), help='default FDE for Filter, C for Census')
    parser.add_argument('--first', type=int, default=1, help='first row, numbered from one')
    parser.add_argument('--last', type=int, help='last row inclusive')
    parser.add_argument('--output', '--out', type=Path, help='directory for one Tor selection')
    parser.add_argument('--seconds', type=float, default=120, help='seconds per map, including replay (default 120)')
    parser.add_argument('--workers', type=int, default=min(8, os.cpu_count() or 1), help='concurrent maps')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--check-input', action='store_true', help='check upstream receipt, digest and row count')
    group.add_argument('--resume', action='store_true', help='skip decided maps, retry OPEN and unvisited maps')
    group.add_argument('--verify', action='store_true', help='check bindings, result hashes, counts and exports')
    group.add_argument('--replay', action='store_true', help='also regenerate and compare all decisions')
    parser.add_argument('--version', action='version', version=VERSION)
    args = parser.parse_intermixed_args(argv)
    if not args.output and not args.check_input:
        parser.error('--output is required for runs and audits')
    if args.workers < 1 or not math.isfinite(args.seconds) or args.seconds <= 0:
        parser.error('--workers and --seconds must be finite and positive')
    try:
        return run(args)
    except (OSError, ValueError, KeyError, TypeError, ImportError, RuntimeError) as error:
        print(f'Tor {VERSION}  {error}', file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print('Interrupted. Use --resume to continue.', file=sys.stderr)
        return 130


if __name__ == '__main__':
    signal.signal(signal.SIGTERM, signal.default_int_handler)
    raise SystemExit(main())
