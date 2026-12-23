"""Discover, certify and exhaust admissible star-shaped regular-panel realizations."""
import argparse
import fcntl
import hashlib
import json
import math
from pathlib import Path
import re
import sys
from time import monotonic

from shared import HERE, V8, source_digest
from discovery import discover, normalize
from exact import atomic_json, same_exact_pose, verified_initial_pose, face_digest, payload_digest
from exhaustive import enumerate_exact, finite_route
from algebraic_proposal import certify_candidate

SCHEMA = 'srp-v9-pipeline-1'
CENSUS = HERE.parent / 'srp-census-realizer-v12/inputs/pass81-candidates.jsonl'


def v8_sources():
    paths = list(V8.glob('*.py')) + list((V8 / 'universal_exact').glob('*.py'))
    digest = hashlib.sha256()
    for path in sorted(paths):
        digest.update(str(path.relative_to(V8)).encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def previous_positives(data, positive_defect):
    case = data.get('case', '')
    if not isinstance(case, str) or not re.fullmatch(r'C[1-9][0-9]*',case):
        return []
    run = V8/'runs'/case
    if not (run/'checkpoint.json').is_file() or not (run/'manifest.json').is_file():
        return []
    manifest = json.loads((run/'manifest.json').read_text())
    if (manifest.get('schema') != 'srp-v8-pipeline-1' or manifest.get('input_sha256') != payload_digest(data)
            or manifest.get('source_sha256') != v8_sources() or manifest.get('positive_defect') != positive_defect):
        return []
    # One atomically published snapshot of the trusted solver. A running v8
    # writer can continue independently. Its coverage state is never imported.
    checkpoint = json.loads((run/'checkpoint.json').read_text())
    if checkpoint.get('schema') != manifest['schema'] or checkpoint.get('candidate_id') != data.get('candidate_id'):
        return []
    result = []
    for record in checkpoint['realizations']:
        if record.get('faces_sha256', face_digest(data['faces'])) != face_digest(data['faces']):
            raise ValueError('Inherited body has the wrong face pattern')
        verified_initial_pose(data['faces'], record)
        result.append(dict(record, source='accepted v8 checkpoint',
                           evidence_directory=str(run/record['evidence_directory']),
                           upstream_source_sha256=manifest['source_sha256']))
    return result


def load_case(name):
    match = re.fullmatch(r'C([1-9][0-9]*)', name.upper())
    if not match:
        raise ValueError('Use a census case such as C41')
    index = int(match.group(1))-1
    rows = CENSUS.read_text().splitlines()
    if index >= len(rows):
        raise ValueError('Case number is outside the bundled census')
    return dict(json.loads(rows[index]), case=f'C{index+1}')


def representation_key(record):
    kind = 'coordinate_model' if 'coordinate_model' in record else 'coordinates_exact'
    return kind, json.dumps(record[kind], sort_keys=True, separators=(',', ':'))


def merge_poses(poses, additions):
    accepted = []
    for record in additions:
        comparisons = [same_exact_pose(record, old) for old in poses]
        if True in comparisons:
            accepted.append(True)
        elif None in comparisons:
            # An unresolved equality must not inflate the realization count.
            # The exhaustive complement still covers this entire candidate.
            accepted.append(False)
        else:
            poses.append(dict(record, id=len(poses)+1))
            accepted.append(True)
    return accepted


def _run(data, out, workers=4, starts=None, discovery_seconds=30., seconds=0.,
         resume=False, positive_defect=False, local_seconds=30., progress=False, cold=False):
    """List accepted bodies during search and mark completeness only on exhaustion.

    Finite enumeration assumes finitely many admissible poses modulo rigid
    motions. Time limits retain an incomplete result and all accepted bodies.
    """
    if workers < 1 or (starts is not None and starts < 0) or any(not math.isfinite(v) or v < 0
                                      for v in (seconds, discovery_seconds, local_seconds)):
        raise ValueError('Expected positive workers and nonnegative finite limits')
    if starts and discovery_seconds <= 0:
        raise ValueError('Discovery starts require a positive discovery time allowance')
    normalize(data)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    began = monotonic()
    input_hash = hashlib.sha256(json.dumps(data, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    manifest = dict(schema=SCHEMA, input_sha256=input_hash, source_sha256=source_digest(),
                    positive_defect=positive_defect, workers=workers)
    manifest_path = out / 'manifest.json'
    if resume:
        if json.loads(manifest_path.read_text()) != manifest:
            raise ValueError('Checkpoint input, source, worker count, or geometric scope changed')
        state = json.loads((out / 'checkpoint.json').read_text())
    else:
        atomic_json(manifest_path, manifest)
        atomic_json(out / 'input.json', data)
        inherited = [] if cold else previous_positives(data,positive_defect)
        state = dict(schema=SCHEMA, realizations=inherited, proposals={}, global_search_complete=False,
                     inherited_positive_count=len(inherited),
                     cumulative_seconds=0., stage='initializing', case=data.get('case'),
                     candidate_id=data.get('candidate_id'))
    previous_seconds = state['cumulative_seconds']
    if starts is None:
        starts = 0 if resume or state['realizations'] or finite_route(data) else 256
    if starts and discovery_seconds <= 0:
        raise ValueError('Discovery starts require a positive time allowance')
    last_progress = None

    def remaining():
        return max(0., seconds-(monotonic()-began)) if seconds else math.inf

    def summary():
        complete = state['global_search_complete']
        result = dict(schema=SCHEMA, status='complete' if complete else 'incomplete',
                      result=('enumeration_complete' if state['realizations'] else 'absence')
                      if complete else 'unresolved', reason=state['last_reason'],
                      global_search_complete=complete, existence_decided=bool(state['realizations']) or complete,
                      accepted_count=len(state['realizations']), realizations_file='realizations.json',
                      inherited_positive_count=state.get('inherited_positive_count',0),
                      exact_progress_file='exact/result.json',
                      case=state['case'], candidate_id=state['candidate_id'],
                      equivalence='fixed vertex labels modulo all Euclidean isometries including reflection',
                      classification_status='provisional', independent_certificate_replay=False,
                      independent_verification='not_requested', cumulative_seconds=state['cumulative_seconds'],
                      stage=state['stage'])
        if state.get('last_exact_search') is not None:
            result['exact_search'] = state['last_exact_search']
        return result

    def body_list(result):
        return dict(schema=SCHEMA, labels=sorted({v for f in data['faces'] for v in f}),
                    equivalence=result['equivalence'], realizations=state['realizations'],
                    count_is_complete=state['global_search_complete'])

    def save(reason, exact_result=None):
        nonlocal last_progress
        state['cumulative_seconds'] = previous_seconds + monotonic()-began
        state['last_reason'] = reason
        if exact_result is not None:
            state['last_exact_search'] = {k: exact_result[k] for k in
                                        ('reason', 'accepted_count', 'global_search_complete', 'cumulative_seconds')}
        result = summary()
        atomic_json(out / 'realizations.json', body_list(result))
        atomic_json(out / 'checkpoint.json', state)
        atomic_json(out / 'result.json', result)
        current = (state['stage'], len(state['realizations']), reason)
        if progress and current != last_progress:
            print(f"[{state['cumulative_seconds']:.1f}s] {state['stage']}: "
                  f"{len(state['realizations'])} accepted; {reason}", file=sys.stderr, flush=True)
            last_progress = current
        return result

    if state['global_search_complete']:
        # A crash after checkpoint publication must not leave a completed run
        # permanently reporting an older, incomplete result on every resume.
        result = summary()
        for name, expected in (('realizations.json', body_list(result)), ('result.json', result)):
            try:
                published = json.loads((out / name).read_text())
            except (FileNotFoundError, json.JSONDecodeError):
                published = None
            if published != expected:
                atomic_json(out / name, expected)
        return result

    save('initializing')
    try:
        discovery_dir = out / 'discovery'
        if starts and remaining() > 0:
            state['stage'] = 'numerical_discovery'
            save('searching')
            proposed = discover(data, discovery_dir, starts=starts, workers=workers,
                                seconds=min(discovery_seconds, remaining()),
                                resume=(discovery_dir / 'manifest.json').exists())
        elif (discovery_dir / 'discovery.json').exists():
            proposed = json.loads((discovery_dir / 'discovery.json').read_text())
        else:
            proposed = {'proposals': []}
        state['stage'] = 'proposal_certification'
        save('searching')
        for proposal in proposed['proposals']:
            if remaining() <= 0:
                return save('time_limit')
            fingerprint = hashlib.sha256(json.dumps(proposal['coordinates'], separators=(',', ':')).encode()).hexdigest()
            tracking = state['proposals'].setdefault(fingerprint, {'attempts': [], 'accepted': False})
            if tracking['accepted'] or tracking.get('last_status') == 'deferred_numerical_nonexposure':
                continue
            attempt = len(tracking['attempts'])
            destination = out / 'proposals' / fingerprint / f'attempt-{attempt}'
            # Previous interrupted attempts remain as evidence and get a fresh sibling.
            while destination.exists():
                attempt += 1
                destination = destination.parent / f'attempt-{attempt}'
            allowance = min(local_seconds if local_seconds else math.inf, remaining())
            if allowance <= 0:
                return save('time_limit')
            result = certify_candidate(data, proposal, destination,
                                       0. if math.isinf(allowance) else allowance, positive_defect)
            tracking['attempts'].append(str(destination.relative_to(out)))
            tracking['last_status'] = result['status']
            if result['positive_certified']:
                record = dict(coordinates_approx=result['coordinates_approx'],
                              source='certified numerical proposal',
                              evidence_directory=str(destination.relative_to(out)),
                              admissibility='exact_metric_proper_embedding_strict_star_and_exposure')
                for name in ('coordinates_exact', 'coordinate_model', 'faces_sha256', 'metric_isolation'):
                    if name in result:
                        record[name] = result[name]
                tracking['accepted'] = merge_poses(state['realizations'], [record])[0]
                if not tracking['accepted']:
                    tracking['last_status'] = 'certified_pose_identity_unresolved'
            save('searching')
        if remaining() <= 0:
            return save('time_limit')
        state['stage'] = 'exhaustive_search'
        save('searching')
        exact_dir = out / 'exact'
        allowance = remaining()
        if allowance <= 0:
            return save('time_limit')

        def found_by_exact(record):
            # The exact engine has already excluded its earlier accepted bodies.
            # Seed records retain their representation and are matched directly.
            key = representation_key(record)
            if not any(representation_key(old) == key for old in state['realizations']):
                state['realizations'].append(dict(record, id=len(state['realizations'])+1,
                                                   evidence_directory='exact'))
                save('searching')

        exact_result = enumerate_exact(data, exact_dir,
                                       seconds=0. if math.isinf(allowance) else allowance,
                                       resume=(exact_dir / 'checkpoint.json').exists(),
                                       positive_defect=positive_defect,
                                       initial_poses=[verified_initial_pose(data['faces'], record)
                                                      for record in state['realizations']],
                                       on_pose=found_by_exact)
        for record in exact_result['realizations']:
            found_by_exact(record)
        if exact_result['global_search_complete'] and len(state['realizations']) != exact_result['accepted_count']:
            raise ArithmeticError('Completed complement omitted a previously certified realization')
        state['global_search_complete'] = exact_result['global_search_complete']
        state['stage'] = 'complete' if state['global_search_complete'] else 'exhaustive_search'
        return save(exact_result['reason'], exact_result)
    except KeyboardInterrupt:
        return save('interrupted')


def run(data, out, workers=4, starts=None, discovery_seconds=30., seconds=0.,
        resume=False, positive_defect=False, local_seconds=30., progress=False, cold=False):
    """Hold one writer lock across discovery, certification and complement search."""
    directory = Path(out)
    directory.mkdir(parents=True, exist_ok=resume)
    with (directory / '.run.lock').open('a+') as lock:
        try:
            fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise RuntimeError('Another enumerator is already writing this run') from error
        return _run(data, directory, workers, starts, discovery_seconds, seconds,
                    resume, positive_defect, local_seconds, progress, cold)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--case')
    source.add_argument('--input', type=Path)
    parser.add_argument('--out', type=Path, help='Defaults to runs/<case> for a census input')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--starts', type=int, help='Override automatic numerical discovery scheduling')
    parser.add_argument('--discovery-seconds', type=float, default=30.)
    parser.add_argument('--local-seconds', type=float, default=30.)
    parser.add_argument('--seconds', type=float, default=0., help='Total soft time budget, zero for unlimited')
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--cold', action='store_true', help='Start without importing trusted v8 positives')
    parser.add_argument('--positive-defect', action='store_true')
    parser.add_argument('--quiet', action='store_true', help='Suppress progress messages on stderr')
    args = parser.parse_args()
    if args.case:
        data = load_case(args.case)
        if not args.out:
            args.out = HERE/'runs'/data['case']
    elif args.input:
        if not args.out:
            parser.error('--input requires --out')
        data = json.loads(args.input.read_text())
    elif args.resume and args.out:
        data = json.loads((args.out / 'input.json').read_text())
    else:
        parser.error('Supply --case or --input for a fresh run')
    resume = args.resume or (args.out/'checkpoint.json').is_file()
    if args.cold and resume:
        parser.error('Use a fresh --out directory with --cold')
    result = run(data, args.out, args.workers, args.starts, args.discovery_seconds,
                 args.seconds, resume, args.positive_defect, args.local_seconds, not args.quiet, args.cold)
    print(json.dumps(result, indent=2))
    return 0 if result['global_search_complete'] else 3


if __name__ == '__main__':
    raise SystemExit(main())
