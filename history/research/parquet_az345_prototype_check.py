"""Compare native AZ345 prototype outputs with archived small spherical maps.

The check streams candidate records in memory only on V=4..8. Production runs
do not need this diagnostic output or the Python reference data.
"""
import argparse
from collections import Counter
from collections import deque
import gzip
import json
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

from parquet_c20_collar import code
from parquet_small_z_models import marked_rings, words_key


OUTPUT = Path(__file__).resolve().parents[1] / 'output'


def records(path):
    with gzip.open(path, 'rt') as src:
        for line in src:
            yield json.loads(line)


def parse_faces(record):
    faces = []
    for field in record.split():
        corners = [tuple(map(int, pair.split('/'))) for pair in field.split(',')]
        verts, angles = zip(*corners)
        if not 3 <= len(verts) <= 5:
            raise ValueError(f'invalid diagnostic record: {field!r}')
        faces.append((verts, angles))
    return faces


def reference(n, ring_table):
    pilot = OUTPUT / 'parquet-az345'
    raw = set()
    pruned = set()
    reflected = set()
    for row in records(pilot / 'raw' / f'v{n:02}.jsonl.gz'):
        faces = [(tuple(v), tuple(w)) for v, w in row['faces']]
        key = row['id']
        if key in raw:
            raise ValueError(f'duplicate archived ID {key}')
        rings = [ring for _, ring in marked_rings(faces)]
        passes = all(r in ring_table for r in rings)
        raw.add(key)
        if passes:
            pruned.add(key)
        category = bool(rings), passes
        if category not in reflected:
            mirror = [(tuple(n - 1 - x for x in reversed(v)), tuple(reversed(w)))
                      for v, w in reversed(faces)]
            mirror_rings = [ring for _, ring in marked_rings(mirror)]
            if code(mirror) != key or sorted(mirror_rings) != sorted(rings):
                raise ValueError(f'reflection or relabelling changed map {key}')
            reflected.add(category)
    known = {r['id'] for r in records(pilot / 'verdicts' / f'v{n:02}.jsonl.gz')
             if r['status'] == 'realized'}
    if not known <= pruned:
        raise ValueError(f'py ring table lost archived realized maps {known-pruned}')
    return raw, pruned, known


def diagnostic_rows(cmd, settings, metric=False):
    # Eliminate inherited run settings, then enable only the desired diagnostic.
    env = {k: v for k, v in os.environ.items() if not k.startswith('AZ345_')}
    env.update(settings)
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          env=env, text=True) as proc:
        try:
            for line in proc.stdout:
                if metric:
                    status, line = line.split(maxsplit=1)
                else:
                    status = None
                yield status, parse_faces(line)
            diag = proc.stderr.read()
            if proc.wait():
                raise RuntimeError(f'{cmd} failed: {diag}')
        finally:
            if proc.poll() is None:
                proc.kill()
                proc.wait()


def native_rows(binary, n, prune, residue=None, metric=False):
    settings = {'AZ345_NO_Z_PRUNE': '0' if prune else '1'}
    if metric:
        settings['AZ345_FILTER_QA'] = '1'
    else:
        settings['AZ345_RAW_SAMPLE'] = '100000'
    cmd = [str(binary), '-pf5u', str(n)]
    if residue:
        cmd.append(residue)
    return diagnostic_rows(cmd, settings, metric)


def ids(rows, label):
    result = set()
    for _, faces in rows:
        key = code(faces)
        if key in result:
            raise ValueError(f'{label} repeats {key}')
        result.add(key)
    return result


def disk_ids(binary, n, mode, index=0, modulus=1):
    cmd = [str(binary), str(n), str(index), str(modulus), mode]
    return ids(diagnostic_rows(cmd, {'AZ345_DISK_QA': '1'}), ' '.join(cmd))


def compare(actual, expected, label):
    missing = expected - actual
    extra = actual - expected
    if missing or extra:
        raise ValueError(f'{label}: {len(missing)} missing, {len(extra)} extra; '
                         f'examples {sorted(missing)[:2]} / {sorted(extra)[:2]}')


def check_disjoint(parts, expected, label):
    combined = set()
    sizes = []
    for part in parts:
        overlap = combined & part
        if overlap:
            raise ValueError(f'{label} residues overlap at {next(iter(overlap))}')
        sizes.append(len(part))
        combined.update(part)
    compare(combined, expected, label)
    return sizes


def check_impossible_lengths(n, removed):
    from parquet_az345_filter import fixed_metric
    if not removed:
        return
    for row in records(OUTPUT / 'parquet-az345' / 'raw' / f'v{n:02}.jsonl.gz'):
        if row['id'] not in removed:
            continue
        faces = [(tuple(v), tuple(w)) for v, w in row['faces']]
        status, _, _ = fixed_metric(faces)
        if status != 'impossible':
            raise ValueError(f'V={n} disk length pass excluded {row["id"]}, '
                             f'whose archived length system is {status}')


def trivalent_hinges_fit(faces, intervals):
    # The completed-map reference compares ranks of exact, unscaled dihedral
    # cosines from QQbar. The producer instead matches scaled Z[sqrt(5)] anchors.
    from collections import defaultdict
    stars = defaultdict(list)
    flanks = defaultdict(list)
    for vertices, labels in faces:
        for j, x in enumerate(vertices):
            y = vertices[(j+1) % len(vertices)]
            a, b = labels[j], labels[(j+1) % len(vertices)]
            stars[x].append(a)
            flanks[min(x,y), max(x,y)].append((a,b) if x < y else (b,a))
    def anchor(v, a, b):
        c = sum(stars[v]) - a - b
        return intervals.get(100*min(a,b) + 10*max(a,b) + c)
    for (x,y), ((a,b), (p,q)) in flanks.items():
        if len(stars[x]) == len(stars[y]) == 3:
            lhs, rhs = anchor(x,a,p), anchor(y,b,q)
            if lhs is None or rhs is None or lhs != rhs:
                return False
    return True


def check_host_hinges(binary, n, angular, known, intervals):
    expected = {row['id'] for row in records(OUTPUT/'parquet-az345'/'raw'/f'v{n:02}.jsonl.gz')
                if row['id'] in angular and trivalent_hinges_fit(row['faces'], intervals)}
    if not known <= expected:
        raise ValueError(f'V={n} exact hinge reference lost {len(known-expected)} controls')
    cmd = [str(binary), '-pf5u', str(n)]
    settings = {'AZ345_RAW_SAMPLE': '100000', 'AZ345_HOST_HINGES': '1'}
    observed = ids(diagnostic_rows(cmd, settings), f'V={n} host hinges')
    compare(observed, expected, f'V={n} host hinge dihedrals')
    return len(observed)


def check_disk(binary, n, raw, angular, known, split, metric):
    compare(disk_ids(binary, n, 'raw'), raw, f'V={n} disk raw')
    compare(disk_ids(binary, n, 'angular'), angular, f'V={n} disk angular')
    kept = disk_ids(binary, n, 'length')
    if not kept <= angular or not known <= kept:
        raise ValueError(f'V={n} disk length pass gained {len(kept-angular)} '
                         f'unknown IDs and lost {len(known-kept)} realized controls')
    check_impossible_lengths(n, angular - kept)
    summary = dict(raw=len(raw), angular=len(angular), length=len(kept))
    if split:
        parts = (disk_ids(binary, n, 'angular', i, 3) for i in range(3))
        summary['residues'] = check_disjoint(parts, angular, f'V={n} disk split')
    if metric:
        cmd = [str(binary), str(n), '0', '1', 'metric']
        rows = diagnostic_rows(cmd, {'AZ345_FILTER_QA': '1'}, metric=True)
        summary['filter'] = check_metric(rows, n, kept, known, partial_lp=True)
    return summary


def check_metric(rows, n, expected, known, partial_lp=False):
    from parquet_az345_filter import filter_map
    counts = Counter()
    covered = set()
    for status, faces in rows:
        key = code(faces)
        if key in covered:
            raise ValueError(f'duplicate native metric record {key}')
        covered.add(key)
        counts[status] += 1
        if key in known and status not in ('advance', 'deferred'):
            raise ValueError(f'native metric filter excluded realized control {key}')
        baseline = filter_map({'id': key, 'faces': faces})['status']
        if status not in (baseline, 'deferred'):
            raise ValueError(f'V={n} map {key}: native={status}, reference={baseline}')
    if partial_lp:
        if not known <= covered or not covered <= expected:
            raise ValueError(f'V={n} disk partial LP gained {len(covered-expected)} '
                             f'or lost {len(known-covered)} realized IDs')
        missing = expected - covered
        check_impossible_lengths(n, missing)
        counts['removed_by_partial_lp'] = len(missing)
    else:
        compare(covered, expected, f'V={n} metric input')
    return dict(counts)


def check_z_controls(archive, allowed):
    with gzip.open(OUTPUT / archive['baseline_file'], 'rt') as src:
        models = json.load(src)['maps']
    models.update(archive['new_maps'])
    counts = Counter()
    occurrences = 0
    witnessed = set()
    sizes = []
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'model-check'
        source = Path(__file__).with_name('parquet_az345_check_models.cpp')
        compiler = shlex.split(os.environ.get('CXX') or 'c++')
        subprocess.run([*compiler, '-O3', '-std=c++17', str(source), '-o', str(binary)], check=True)
        keys = list(models)
        for start in range(0, len(keys), 200):
            batch = keys[start:start+200]
            lines = []
            for key in batch:
                faces = [(tuple(v), tuple(w)) for v, w in models[key]['faces']]
                rings = [ring for _, ring in marked_rings(faces)]
                if not rings or not all(r in allowed for r in rings):
                    raise ValueError(f'archived model {key} is missing a Z collar')
                witnessed.update(rings)
                occurrences += len(rings)
                labels = sorted({v for vs, _ in faces for v in vs})
                dense = {v: i for i, v in enumerate(labels)}
                sizes.append(len(dense))
                fields = [len(faces)]
                for vs, ws in faces:
                    fields.append(len(vs))
                    for v, w in zip(vs, ws):
                        fields.extend((dense[v], w))
                lines.append(' '.join(map(str, fields)))
            proc = subprocess.run([str(binary)], input='\n'.join(lines)+'\n',
                                  capture_output=True, text=True, check=True)
            statuses = proc.stdout.splitlines()
            if len(statuses) != len(batch):
                raise RuntimeError(f'missing verdicts in model controls batch {start}')
            for key, status in zip(batch, statuses):
                if status not in ('advance', 'deferred'):
                    raise ValueError(f'archived realized model {key} received {status}')
                counts[status] += 1
    return dict(z_controls=len(models), vertex_range=[min(sizes), max(sizes)],
                z_occurrences=occurrences, witnessed_belts=len(witnessed), metric=dict(counts))


def open_controls(archive):
    pilot = OUTPUT / 'parquet-az345'
    for n in range(4, 9):
        known = {r['id'] for r in records(pilot / 'verdicts' / f'v{n:02}.jsonl.gz')
                 if r['status'] == 'realized'}
        for row in records(pilot / 'raw' / f'v{n:02}.jsonl.gz'):
            if row['id'] in known:
                yield row['id'], n, row['faces']

    # Two reproducible choices per five-vertex band above the pilot range.
    # Include the maximum order as its own stratum.
    with gzip.open(OUTPUT / archive['baseline_file'], 'rt') as src:
        models = json.load(src)['maps']
    models.update(archive['new_maps'])
    groups = {}
    for key, row in sorted(models.items()):
        n = len({v for vs, _ in row['faces'] for v in vs})
        if n < 9:
            continue
        group = n // 5
        groups.setdefault(group, []).append((key, n, row['faces']))
    for group in groups.values():
        yield group[0]
        if len(group) > 1:
            yield group[-1]


def connected_prefixes(faces, root):
    around = {}
    for i, (vs, _) in enumerate(faces):
        for a, b in zip(vs, vs[1:] + vs[:1]):
            if (a, b) in around:
                raise ValueError('incoherent archived face orientation')
            around[a, b] = i
    queue = deque([root])
    seen = {root}
    while queue:
        i = queue.popleft()
        vs, _ = faces[i]
        for a, b in zip(vs, vs[1:] + vs[:1]):
            other = around[b, a]
            if other not in seen:
                seen.add(other)
                queue.append(other)
        yield faces[i]
    if len(seen) != len(faces):
        raise ValueError('disconnected archived face map')


def check_open_gram(archive):
    records_checked = Counter()
    sizes = []
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / 'patch-check'
        source = Path(__file__).with_name('parquet_az345_check_patches.cpp')
        compiler = shlex.split(os.environ.get('CXX') or 'c++')
        subprocess.run([*compiler, '-O3', '-std=c++17', str(source), '-o', str(binary)], check=True)
        for key, n, faces in open_controls(archive):
            sizes.append(n)
            records_checked['pilot_maps' if n <= 8 else 'larger_maps'] += 1
            labels = sorted({v for vs, _ in faces for v in vs})
            dense = {v: i for i, v in enumerate(labels)}
            for mirrored in (False, True):
                fs = faces
                if mirrored:
                    fs = [(list(reversed(v)), list(reversed(w))) for v, w in reversed(faces)]
                root = len(fs)//2 if mirrored else 0
                ordered = list(connected_prefixes(fs, root))
                m = len(ordered)
                checkpoints = (range(1, m + 1) if n <= 8 else
                               sorted({1, 4, m // 2, m - 1, m}))
                lines = []
                for stop in checkpoints:
                    fields = [n, stop]
                    for vs, ws in ordered[:stop]:
                        fields.append(len(vs))
                        for v, w in zip(vs, ws):
                            fields.extend((dense[v], w))
                    lines.append(' '.join(map(str, fields)))
                proc = subprocess.run([str(binary)], input='\n'.join(lines)+'\n',
                                      text=True, capture_output=True, check=True)
                results = proc.stdout.splitlines()
                if len(results) != len(checkpoints):
                    raise ValueError(f'missing partial Gram verdicts for {key}')
                for stop, line in zip(checkpoints, results):
                    directions, stars, incremental, metric, direction_gram = line.split()
                    positive = ('advance', 'deferred')
                    if ((directions, stars, incremental) != ('1', '1', '1') or
                            metric not in positive or direction_gram not in positive):
                        raise ValueError(f'known model {key}, mirrored={mirrored}, prefix {stop}/{m}: '
                                         f'directions={directions} stars={stars}/{incremental} '
                                         f'metric={metric} direction_gram={direction_gram}')
                    records_checked['full_submaps' if stop == m else 'open_submaps'] += 1
                    records_checked['length_gram_' + metric] += 1
                    records_checked['direction_gram_' + direction_gram] += 1
    return dict(open_gram_controls=dict(records_checked), vertex_range=[min(sizes), max(sizes)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path, help='compiled native plantri plugin executable')
    parser.add_argument('--filter-binary', type=Path, help='also verify the native geometry filter')
    parser.add_argument('--through', type=int, choices=range(4, 9), default=8)
    parser.add_argument('--disk-binary', type=Path, help='also verify the open-disk generator')
    parser.add_argument('--disk-through', type=int, choices=range(4, 9), default=6)
    parser.add_argument('--disk-metric', action='store_true',
                        help='check the full fixed-metric stage on each disk survivor')
    parser.add_argument('--z-controls', action='store_true',
                        help='also check all 6,156 archived Z realizations (about two minutes)')
    parser.add_argument('--open-gram', action='store_true',
                        help='check open- and full-map Gram filters on known realizations up to V=50')
    parser.add_argument('--host-hinges', action='store_true',
                        help='compare incremental host hinge pruning with QQbar dihedrals on complete maps')
    args = parser.parse_args()
    if args.disk_metric and args.disk_binary is None:
        parser.error('--disk-metric requires --disk-binary')
    with gzip.open(OUTPUT / 'parquet-small-z-census.json.gz', 'rt') as src:
        archive = json.load(src)
    allowed = {words_key(r['ring']) for r in archive['belts'].values()}
    if args.host_hinges:
        from parquet_small_z_3355_cap_inputs import hinge_table
        intervals = {k: (lo, hi) for k, lo, hi in hinge_table()}
    binary = args.binary.resolve()
    for n in range(4, args.through + 1):
        raw, expected, known = reference(n, allowed)
        compare(ids(native_rows(binary, n, False), f'V={n} raw'), raw, f'V={n} raw')
        native = ids(native_rows(binary, n, True), f'V={n} angular')
        compare(native, expected, f'V={n} ring-pruned')
        out = dict(vertices=n, raw=len(raw), pruned=len(native), realized_controls=len(known))
        if args.host_hinges:
            out['host_hinges'] = check_host_hinges(binary, n, native, known, intervals)
        if n == args.through:
            parts = (ids(native_rows(binary, n, True, f'{k}/3'), f'V={n} residue {k}')
                     for k in range(3))
            out['residues'] = check_disjoint(parts, native, f'V={n} plantri split')
        if args.filter_binary:
            rows = native_rows(args.filter_binary.resolve(), n, prune=True, metric=True)
            out['native_filter'] = check_metric(rows, n, native, known)
        if args.disk_binary and n <= args.disk_through:
            out['disk'] = check_disk(args.disk_binary.resolve(), n, raw, native, known,
                                     split=(n == min(args.through, args.disk_through)),
                                     metric=args.disk_metric)
        print(json.dumps(out, sort_keys=True), flush=True)
    if args.z_controls:
        print(json.dumps(check_z_controls(archive, allowed), sort_keys=True), flush=True)
    if args.open_gram:
        print(json.dumps(check_open_gram(archive), sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
