"""Parallel disk census. Each run owns its collar proofs, native journals and export."""
import argparse
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
import fcntl
import hashlib
import itertools
import json
import math
import multiprocessing
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

from domain import domain, prepare_tables

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from geometry.collar import check_collar, replay_collar
from maps import identity

PASSES = (10, 8, 6, 5, 4, 3)
GATE_CHUNK = 8


def save(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(data, indent=2) + '\n')
    tmp.replace(path)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(work, n):
    files = [p for p in HERE.iterdir() if p.suffix in ('.py', '.cpp', '.hpp')]
    files += [HERE.parent / 'maps.py', *(HERE.parent / 'geometry').glob('*.py')]
    cfg = dict(engine='census-2.0-disks', marked_face=n, run_id=os.getenv('CENSUS_RUN_ID'),
               sources={str(p.relative_to(HERE.parent)): digest(p) for p in sorted(files)})
    path = work / 'configuration.json'
    if path.exists():
        if json.loads(path.read_text()) != cfg:
            raise ValueError('The pass or sources changed. Choose a fresh output directory.')
    else:
        if any(p.name != 'manager.lock' for p in work.iterdir()):
            raise ValueError('An output directory without a configuration must be empty.')
        save(path, cfg)
    # Reconstruct the arithmetic tables on every invocation. The per-root
    # receipts below bind to their ordering through the source configuration.
    data = domain(n)
    prepare_tables(work, data)
    save(work / 'collars.json', data)
    binary = work / 'disks'
    fingerprint = work / 'build.json'
    cxx = os.environ.get('CXX', 'c++')
    if not (binary.is_file() and fingerprint.is_file() and
            json.loads(fingerprint.read_text()) == {'compiler': cxx, 'sha256': digest(binary)}):
        temp = work / 'disks.tmp'
        subprocess.run([cxx, '-O3', '-std=c++17', str(HERE/'disks.cpp'), '-o', str(temp)], check=True)
        temp.replace(binary)
        save(fingerprint, {'compiler': cxx, 'sha256': digest(binary)})
    for name in ('gates', 'coverage', 'raw'):
        (work / name).mkdir(exist_ok=True)
    return data


def ignore_interrupt():
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def batches(seq, size):
    it = iter(seq)
    while items := list(itertools.islice(it, size)):
        yield items


def ordered_pool(function, jobs, workers):
    """Deterministic streaming order, bounded input and result queues."""
    if workers == 1:
        yield from map(function, jobs)
        return
    # Spawn avoids inheriting the manager lock and any open output streams.
    ctx = multiprocessing.get_context('spawn')
    with ProcessPoolExecutor(workers, mp_context=ctx, initializer=ignore_interrupt) as pool:
        pending = deque()
        for job in jobs:
            pending.append(pool.submit(function, job))
            if len(pending) >= workers * 3:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def gate_batch(job):
    results = []
    for root, words in job:
        verdict = check_collar(words)
        if verdict['excluded'] and not replay_collar(words, verdict['certificate']):
            raise RuntimeError(f'Collar certificate failed replay for root {root}')
        results.append(dict(root=root, **verdict))
    return results


def screen(work, data, workers, progress):
    total = len(data['cycles'])
    def path(start):
        return work / 'gates' / f'{start}.json'
    def tasks():
        for start in range(0, total, GATE_CHUNK):
            if progress.stop():
                return
            if path(start).exists():
                continue
            batch = []
            for root in range(start, min(start + GATE_CHUNK, total)):
                words = [data['states'][i] for i in data['cycles'][root]]
                batch.append((root, words))
            yield batch
    for rows in ordered_pool(gate_batch, tasks(), min(workers, (total+GATE_CHUNK-1)//GATE_CHUNK)):
        save(path(rows[0]['root']), rows)
        progress.report('collar tests')
    rejected, retained = set(), set()
    certs = work / 'collar-certificates.jsonl'
    temp = certs.with_suffix('.tmp')
    with temp.open('w') as fp:
        for start in range(0, total, GATE_CHUNK):
            if not path(start).exists():
                if not progress.stop():
                    raise ValueError(f'Missing collar tests from index {start}')
                continue
            rows = json.loads(path(start).read_text())
            if [row['root'] for row in rows] != list(range(start, min(start + GATE_CHUNK, total))):
                raise ValueError(f'Inconsistent collar indices at {start}')
            for row in rows:
                if row['excluded']:
                    if not row['certificate']:
                        raise ValueError('Geometric exclusion without a certificate')
                    rejected.add(row['root'])
                    print(json.dumps(row, separators=(',', ':')), file=fp)
                else:
                    retained.add(row['root'])
    temp.replace(certs)
    return rejected, retained


def completed(work, retained):
    """Check the exact root set and journal lengths, including empty roots."""
    done = set()
    for path in (work/'coverage').glob('*.done'):
        root = int(path.stem)
        if root not in retained or root in done or path.name != f'{root}.done':
            raise ValueError(f'Unexpected completion receipt {path}')
        nodes, length = map(int, path.read_text().split())
        journal = work/'raw'/f'{root}.jsonl'
        if nodes < 1 or journal.stat().st_size != length:
            raise ValueError(f'Incomplete journal for collar {root}')
        done.add(root)
    return done


def enumerate_disks(work, retained, workers, progress):
    pending = deque(sorted(retained - completed(work, retained)))
    live = {}
    try:
        while pending or live:
            if progress.stop():
                break
            while pending and len(live) < workers:
                root = pending.popleft()
                live[root] = subprocess.Popen([str(work/'disks'), str(root)], cwd=work)
            for root, proc in list(live.items()):
                if proc.poll() is None:
                    continue
                del live[root]
                if proc.returncode:
                    raise RuntimeError(f'Disk worker {root} exited with {proc.returncode}')
                if not progress.stop() and not (work/'coverage'/f'{root}.done').exists():
                    raise RuntimeError(f'Disk worker {root} returned without a receipt')
            progress.report('disk growth')
            if live:
                time.sleep(.02)
    finally:
        for proc in live.values():
            if proc.poll() is None:
                proc.terminate()
        for root, proc in live.items():
            if proc.wait() not in (0, -signal.SIGTERM, -signal.SIGINT):
                raise RuntimeError(f'Disk worker {root} failed during shutdown')
    return completed(work, retained)


def unique_rows(work, done, workers):
    """Sort canonical JSON byte strings. Equal codes get the least enumerated collar."""
    if not done:
        return
    env = dict(os.environ, LC_ALL='C')
    command = ['sort', '-T', '.']
    if sys.platform.startswith('linux') and 'GNU' in subprocess.getoutput('sort --version'):
        command += [f'--parallel={workers}', '-S', '1G']
    command += [f'raw/{i}.jsonl' for i in sorted(done)]
    previous = owner = None
    with subprocess.Popen(command, env=env, cwd=work, stdout=subprocess.PIPE) as proc:
        for row in proc.stdout:
            if not row.endswith(b'\n'):
                raise ValueError('Unterminated journal row')
            code, root = row.rsplit(b'\t', 1)
            root = int(root)
            if root not in done:
                raise ValueError('Unexpected journal owner')
            if code == previous:
                owner = min(root, owner)
            else:
                if previous is not None:
                    yield previous, owner
                previous, owner = code, root
        if proc.wait():
            raise RuntimeError(f'External sort exited with {proc.returncode}')
        if previous is not None:
            yield previous, owner


def encode_batch(job):
    n, sizes, rows = job
    result = []
    for code, root in rows:
        faces = json.loads(code)
        counts = Counter(map(len, faces))
        nv = len({v for face in faces for v in face})
        ne = sum(map(len, faces)) // 2
        if n not in counts or counts.keys() - sizes or nv - ne + len(faces) != 2:
            raise ValueError('Closed output violates domain or Euler identity')
        row = dict(schema='srp-closed-candidate-v1', candidate_id=identity(faces),
                   origin=dict(source='marked face disk census', marked_face=n, collar=root),
                   faces=faces, vertex_count=nv, edge_count=ne, face_count=len(faces),
                   face_counts={str(k): counts[k] for k in sorted(counts)})
        result.append(json.dumps(row, separators=(',', ':')) + '\n')
    return len(rows), ''.join(result).encode()


def export(work, data, done, workers, progress):
    path = work/'candidates.jsonl'
    temp = path.with_suffix('.tmp')
    count = 0
    sha = hashlib.sha256()
    stream = unique_rows(work, done, workers)
    jobs = ((data['n'], set(data['sizes']), batch) for batch in batches(stream, 1024))
    with temp.open('wb') as fp:
        for length, block in ordered_pool(encode_batch, jobs, workers):
            fp.write(block)
            sha.update(block)
            count += length
            progress.report('export', candidates=count)
    temp.replace(path)
    return count, sha.hexdigest()


class Progress:
    def __init__(self, work, data, seconds):
        self.work = work
        self.start = time.monotonic()
        self.seconds = seconds
        self.stopping = False
        self.last = 0.
        self.common = dict(marked_face=data['n'], pass_number=data['n'], face_sizes=data['sizes'],
                           collars=len(data['cycles']), vertex_bound=data['vertex_bound'])

    def interrupt(self, *_):
        self.stopping = True

    def stop(self):
        return self.stopping or (self.seconds > 0 and time.monotonic()-self.start >= self.seconds)

    def report(self, stage, force=False, **extra):
        now = time.monotonic()
        if not force and now-self.last < 10:
            return
        self.last = now
        tested = sum(min(GATE_CHUNK, self.common['collars'] - int(path.stem))
                     for path in (self.work/'gates').glob('*.json'))
        done = sum(1 for _ in (self.work/'coverage').glob('*.done'))
        info = dict(self.common, stage=stage, enumeration_exhausted=False,
                    tested_collars=tested, disk_exhausted_collars=done,
                    wall_seconds=round(now-self.start, 2), **extra)
        save(self.work/'status.json', info)
        print(json.dumps(info), flush=True)


def run(args, work):
    data = prepare(work, args.n)
    progress = Progress(work, data, args.seconds)
    for sig in (signal.SIGINT, signal.SIGTERM):
        signal.signal(sig, progress.interrupt)
    progress.report('collar tests', force=True)
    rejected, retained = screen(work, data, args.workers, progress)
    progress.report('disk growth', force=True, geometry_excluded_collars=len(rejected))
    done = enumerate_disks(work, retained, args.workers, progress)
    progress.report('export', force=True)
    count, sha = export(work, data, done, args.workers, progress)
    covered = done | rejected
    total = len(data['cycles'])
    complete = covered == set(range(total)) and not (done & rejected)
    summary = dict(progress.common, exhausted_collars=len(covered), open_collars=total-len(covered),
                   disk_exhausted_collars=len(done), geometry_excluded_collars=len(rejected),
                   enumeration_exhausted=complete, candidates=count, catalogue_sha256=sha,
                   wall_seconds=round(time.monotonic()-progress.start, 2),
                   run_state='complete' if complete else 'paused')
    save(work/'status.json', summary)
    save(work/'summary.json', summary)
    print(json.dumps(summary), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int, choices=PASSES)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--seconds', type=float, default=0, help='search allowance after setup, zero means unlimited')
    args = parser.parse_args()
    if args.workers < 1 or not math.isfinite(args.seconds) or args.seconds < 0:
        parser.error('workers must be positive and time finite and nonnegative')
    work = args.output.resolve()
    work.mkdir(parents=True, exist_ok=True)
    with (work/'manager.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run(args, work)


if __name__ == '__main__':
    main()
