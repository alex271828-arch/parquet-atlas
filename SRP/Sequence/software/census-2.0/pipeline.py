"""Run, resume or independently verify a self-contained SRP Census 2.0 campaign."""
import argparse
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import platform
import signal
import subprocess
import sys
import time
import uuid

from proof_checks import check_ambient, check_odd

ROOT = Path(__file__).resolve().parent
VERSION = '2.0'
ORDER = (11, 9, 7, 10, 8, 6, 5, 4, 3)
ODD = (11, 9, 7)
BRIDGE = 'ambient'
DEFAULT = ROOT.parent.parent / 'output/census-2.0' if ROOT.parent.name == 'software' else Path('census-runs')


def plan(selection):
    if selection == 'all':
        return (*ODD, BRIDGE, *ORDER[3:])
    n = int(selection)
    return (9, 7, BRIDGE, n) if n in (10, 8) else (n,)


def sizes(n):
    earlier = ORDER[:ORDER.index(n)]
    return [k for k in range(3, n+1) if k not in earlier]


def label(stage):
    return BRIDGE if stage == BRIDGE else f'pass-{stage:02d}'


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def save(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True) + '\n')
    tmp.replace(path)


def sources():
    paths = [ROOT / 'census', ROOT / 'requirements.txt']
    for d in ('', 'geometry', 'disk', 'marked', 'marked/geometry'):
        paths.extend(p for p in (ROOT / d).iterdir() if p.suffix in {'.py', '.hpp', '.cpp', '.inc'})
    return {str(p.relative_to(ROOT)): digest(p) for p in sorted(paths)}


def runtime():
    import flint
    cc = os.environ.get('CXX', 'c++')
    compiler = subprocess.check_output([cc, '--version'], text=True).splitlines()[0]
    return dict(python=platform.python_version(), os=platform.system(), arch=platform.machine(),
                compiler=compiler, python_flint=flint.__version__, flint=flint.__FLINT_VERSION__)


def summary(folder):
    return load(folder / 'summary.json')


def latest(folder):
    paths = [folder / key for key in ('summary.json', 'status.json') if (folder / key).is_file()]
    return load(max(paths, key=lambda p: p.stat().st_mtime_ns)) if paths else {}


def status(root):
    manifest = load(root / 'run.json')
    progress = {}
    for stage in manifest['plan']:
        name = label(stage)
        info = latest(root / name)
        row = {k: info[k] for k in ('stage', 'tested_collars', 'disk_exhausted_collars', 'geometry_excluded_collars',
                                      'wall_seconds', 'candidates',
                                      'collars', 'open_collars', 'exhausted_collars',
                                     'enumeration_exhausted', 'run_state') if k in info}
        row['verified'] = (root / 'receipts' / (name + '.json')).is_file()
        progress[name] = row
    return dict(run_id=manifest['run_id'], output=str(root), stages=progress,
                complete=(root/'complete.json').exists() and all(v['verified'] for v in progress.values()))


def check_words(n, domain):
    words = domain['retained'] if n in ODD else domain['links']
    menu = sizes(n)
    actual = domain['allowed_face_sizes'] if n in ODD else domain['sizes']
    if list(actual) != menu or not words or not any(n in w for w in words):
        raise ValueError(f'Pass {n}: missing or incorrect vertex alphabet')
    if any(len(w) not in (3, 4, 5) or any(k not in menu for k in w) for w in words):
        raise ValueError(f'Pass {n}: prohibited face in a vertex word')
    return len(words)


def check_roots(folder, domain, info):
    """Require a partition of all collars. Equal totals alone do not suffice."""
    total = len(domain['cycles'])
    done = {int(p.stem) for p in (folder / 'coverage').glob('*.done')}
    rejected = set()
    with (folder / 'collar-certificates.jsonl').open() as f:
        for line in f:
            row = json.loads(line)
            k = row['root']
            if k in rejected or row['excluded'] is not True or not row['certificate']:
                raise ValueError(f'Invalid or duplicate exclusion at collar {k}')
            rejected.add(k)
    if (done & rejected or done | rejected != set(range(total)) or
            info['collars'] != total or info['open_collars'] != 0 or
            info['disk_exhausted_collars'] != len(done) or
            info['geometry_excluded_collars'] != len(rejected)):
        raise ValueError('Incomplete or inconsistent collar coverage')


def run_child(cmd, capture=False):
    cmd = [sys.executable, '-B', '-u', *map(str, cmd)]
    # Keep the driver alive until the active engine finishes checkpointing.
    child = subprocess.Popen(cmd, stdout=subprocess.PIPE if capture else None, text=True,
                             start_new_session=True)
    def forward(signum, frame):
        if child.poll() is None:
            child.send_signal(signum)
    saved = {s: signal.signal(s, forward) for s in (signal.SIGINT, signal.SIGTERM)}
    try:
        out, _ = child.communicate()
    finally:
        for s, old in saved.items():
            signal.signal(s, old)
    if child.returncode:
        raise RuntimeError(f'{Path(cmd[3]).name} exited with status {child.returncode}')
    return json.loads(out) if capture else None


def generate(stage, root, workers, seconds):
    folder = root / label(stage)
    if stage == BRIDGE:
        cmd = [ROOT/'marked/ambient.py', '--pass7', root/label(7), '--pass9', root/label(9)]
    elif stage in ODD:
        cmd = [ROOT/'marked/run.py', stage]
    else:
        cmd = [ROOT/'disk/run.py', stage]
        if seconds:
            cmd += ['--seconds', seconds]
    run_child([*cmd, '--output', folder, '--workers', workers])


def audit(stage, folder, workers, deep):
    info = summary(folder)
    config = 'marked-configuration.json' if stage in ODD or stage == BRIDGE else 'configuration.json'
    if load(folder/config)['run_id'] != os.environ['CENSUS_RUN_ID']:
        raise ValueError(f'{folder.name}: unrelated checkpoint')
    if info['enumeration_exhausted'] is not True:
        raise ValueError(f'{folder.name} is incomplete')
    if stage == BRIDGE:
        check_ambient(folder, info)
        return dict(excluded_sizes=info['excluded_sizes'])
    menu = load(folder / ('link-domain.json' if stage in ODD else 'collars.json'))
    count = check_words(stage, menu)
    if stage in ODD:
        check_odd(folder, stage, info)
    else:
        check_roots(folder, menu, info)
    cmd = [ROOT/'verify.py', stage, '--output', folder, '--workers', workers]
    report = run_child(cmd + (['--deep'] if deep else []), capture=True)
    if report['candidates'] != info['candidates'] or report['pass_number'] != stage:
        raise ValueError('Verifier and engine disagree')
    report.update(vertex_words=count, face_sizes=sizes(stage))
    return report


def evidence(folder):
    """Bind reports, word inventories and the interval databases for the proof audit."""
    return {str(p.relative_to(folder)): digest(p)
            for p in sorted(folder.rglob('*')) if p.suffix in {'.json', '.sqlite'} and p.is_file()} | {
                p.name: digest(p) for p in (folder/'collar-certificates.jsonl',)
                if p.is_file()}


def check_receipt(run_id, stage, folder, receipt):
    if (receipt['run_id'] != run_id or receipt['stage'] != stage or
            receipt['evidence'] != evidence(folder) or
            summary(folder)['enumeration_exhausted'] is not True):
        raise ValueError(f'{folder.name}: completed evidence changed')
    if stage != BRIDGE:
        if digest(folder/'candidates.jsonl') != receipt['report']['catalogue_sha256']:
            raise ValueError(f'{folder.name}: catalogue changed')


def execute(args, root, stages):
    path = root / 'run.json'
    if args.resume or args.verify:
        manifest = load(path)
        if args.resume and args.deep and not manifest['deep']:
            raise ValueError('Use --verify --deep after the run to upgrade all checks.')
        args.deep = args.deep or manifest['deep']
        if manifest['version'] != VERSION:
            raise ValueError('Wrong Census release')
        if manifest['plan'] != list(stages) or manifest['sources'] != sources():
            raise ValueError('The selected plan or code differs from the original run.')
        if args.resume and (root/'complete.json').exists():
            raise ValueError('This run is already closed. Use --verify or a new directory.')
        if args.resume and manifest['runtime'] != runtime():
            raise ValueError('Resume with the original runtime or use an empty directory.')
    else:
        if any(p.name != '.lock' for p in root.iterdir()):
            raise ValueError('Choose an empty output root. Use --resume only for this same Census 2.0 run.')
        manifest = dict(version=VERSION, run_id=str(uuid.uuid4()), started=now(), plan=stages, deep=args.deep,
                        sources=sources(), runtime=runtime())
        save(path, manifest)
    run_id = manifest['run_id']
    os.environ['CENSUS_RUN_ID'] = run_id
    receipts = root/'receipts'
    if not args.verify:
        receipts.mkdir(exist_ok=True)
    for stage in stages:
        name = label(stage)
        folder, record = root/name, receipts/(name + '.json')
        if record.exists() or args.verify:
            receipt = load(record)
            check_receipt(run_id, stage, folder, receipt)
            if args.verify:
                report = audit(stage, folder, args.workers, args.deep)
                print(name, 'verified', json.dumps(report))
            else:
                print(name, 'already verified in this run')
            continue
        if sources() != manifest['sources']:
            raise ValueError('Source files changed during the run')
        print(now(), name, 'starting', 'workers', args.workers)
        start = time.monotonic()
        generate(stage, root, args.workers, args.seconds)
        if summary(folder)['enumeration_exhausted'] is not True:
            print(name, 'incomplete. Resume with --resume after checking the summary.')
            return 1
        print(now(), name, 'checking')
        report = audit(stage, folder, args.workers, args.deep)
        if sources() != manifest['sources']:
            raise ValueError('Source files changed during the run')
        save(record, dict(run_id=run_id, stage=stage, report=report, evidence=evidence(folder),
                          finished=now(), workers=args.workers, seconds=time.monotonic()-start))
        print(now(), name, 'complete', json.dumps(report))
    if not args.verify:
        save(root/'complete.json', dict(run_id=run_id, plan=stages,
             receipts={label(s): digest(receipts/(label(s)+'.json')) for s in stages}))
    else:
        done = load(root/'complete.json')
        if done['run_id'] != run_id or done['receipts'] != {
                label(s): digest(receipts/(label(s)+'.json')) for s in stages}:
            raise ValueError('Completion record mismatch')
    return 0


def workers_available():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 1


def main():
    p = argparse.ArgumentParser(prog='census', description=__doc__)
    p.add_argument('selection', choices=['all', *map(str, ORDER)], metavar='N|all',
                   help='maximum face size 3 through 11, or all passes in proof order')
    p.add_argument('--version', action='version', version='SRP Census ' + VERSION)
    p.add_argument('--output', type=Path, default=DEFAULT,
                   help='new run root containing pass-NN subdirectories (default: %(default)s)')
    p.add_argument('--workers', type=int, default=workers_available(),
                   help='available worker processes (default: %(default)s)')
    p.add_argument('--seconds', type=float, help='pause a single disk search after a time budget')
    p.add_argument('--deep', action='store_true', help='independently canonicalize every exported map')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--resume', action='store_true', help='continue the identical run, using its own checkpoints')
    mode.add_argument('--verify', action='store_true', help='verify the closed run, without historical controls')
    mode.add_argument('--status', action='store_true', help='inspect a running or stopped job')
    mode.add_argument('--plan', action='store_true', help='print order and permitted face alphabets')
    mode.add_argument('--links', action='store_true', help='derive vertex words for one pass without searching')
    a = p.parse_args()
    if a.workers <= 0:
        p.error('workers must be positive')
    stages = plan(a.selection)
    if a.seconds is not None and (not 0 < a.seconds < float('inf') or stages[-1] in ODD or
                                 a.selection == 'all' or a.verify or a.status or a.plan or a.links):
        p.error('--seconds needs a positive finite budget and one disk pass')
    root = a.output.resolve()
    if a.plan:
        print(json.dumps([dict(stage=label(s), face_sizes=sizes(s)) if s != BRIDGE else
                          dict(stage=BRIDGE, purpose='prove odd-face exclusions for 10 and 8')
                          for s in stages], indent=2))
        return 0
    if a.links:
        if a.selection == 'all':
            p.error('--links expects one pass')
        n = int(a.selection)
        if n in ODD:
            sys.path[:0] = [str(ROOT/'marked'), str(ROOT/'marked/geometry')]
            from domain import audit_domain
            data = audit_domain(n)
        else:
            sys.path.insert(0, str(ROOT/'disk'))
            from domain import link_domain
            data = link_domain(n)
        check_words(n, data)
        words = data['retained'] if n in ODD else data['links']
        print(json.dumps(dict(pass_number=n, face_sizes=sizes(n), links=words,
                              marked_links=[w for w in words if n in w])))
        return 0
    if a.status:
        print(json.dumps(status(root), indent=2))
        return 0
    if not (a.resume or a.verify):
        if root.exists() and any(p.name != '.lock' for p in root.iterdir()):
            p.error('Choose an empty output root or explicitly use --resume for the same run')
        root.mkdir(parents=True, exist_ok=True)
    with (root/'.lock').open('rb' if a.verify or a.resume else 'a+b') as lock:
        fcntl.flock(lock, (fcntl.LOCK_SH if a.verify else fcntl.LOCK_EX) | fcntl.LOCK_NB)
        return execute(a, root, stages)


if __name__ == '__main__':
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, ImportError, RuntimeError, subprocess.CalledProcessError) as exc:
        sys.exit(f'Census stopped: {exc}')
