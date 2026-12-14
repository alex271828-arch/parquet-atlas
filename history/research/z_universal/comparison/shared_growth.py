"""Grow vertices simultaneously for several pass Z inventories and degree counts.

Example command

    python3.10 research/z_universal/comparison/shared_growth.py \\
        --budget 9,1,9,3 --bins 128 --grid 128 --output tmp/z-universal/shared-21.json

--budget fixes U=A+Z with Z>=2. Repeat it or --exact to combine inventories.
--through V includes all grouped inventories through V vertices. A batch of
one runs separate trees. Grid zero disables early joint fold propagation
and fold lookahead. The original per-face fold bounds remain active.
Use --angular-only to stop before exact geometry. Any truncated root or
unknown decision leaves the inventory open.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic

from vertex_growth import (CollarTable, charge, compile_worker, degree_histograms,
                           evaluate, filtered_menu, inventories, options, output_map,
                           pack, prepare, register_surface)
from joint_charts import boxes


def quota(job):
    inv = job['inventory']
    u, p = inv.get('A', 0) + inv['Z'], inv.get('P', 0)
    return (*job['histogram'], 3*inv.get('T', 0) + 2*u, 4*inv.get('R', 0),
            5*p, 2*u, 24-2*p)


def families(jobs):
    # Only the fold masks are relaxed by union. Each inventory retains its
    # own list of permitted families and its own mandatory root alternatives.
    rows = {}
    roots = {}
    for j, job in enumerate(jobs):
        bit = 1 << j
        for i, row in enumerate(job['rows']):
            key = tuple(row['fans'])
            if key not in rows:
                rows[key] = dict(fans=key, edge_cells=[0]*len(key), available=0, roots=0)
            merged = rows[key]
            if merged['available'] & bit:
                raise ValueError('duplicate collar in one menu')
            merged['available'] |= bit
            for k, mask in enumerate(row['edge_cells']):
                merged['edge_cells'][k] |= mask
            if i < job['roots']:
                merged['roots'] |= bit
                roots[key] = merged
    return list(roots.values()) + [r for r in rows.values() if not r['roots']]


def write_table(path, jobs, bins, grid):
    rows = families(jobs)
    directed = [sorted(options(row)) for row in rows]
    words = sorted({w[i:] + w[:i] for group in directed for row in group
                    for w, _ in row for i in range(len(w))})
    indices = {w:i for i,w in enumerate(words)}
    with path.open('w') as stream:
        print(len(words), sum(map(len, directed)), file=stream)
        print(-len(jobs), grid, file=stream)
        for job in jobs:
            print(*quota(job), file=stream)
        for w in words:
            degree = [int(len(w)==d) for d in range(3,6)]
            print(indices[w[1:]+w[:1]], indices[w[-1:]+w[:-1]], len(w),
                  *degree, *(w.count(c) for c in '3456'), charge(w), file=stream)
        for i, group in enumerate(directed):
            for row in group:
                is_z = len(row)==4 and row[0][0][0]!=row[2][0][0]
                print(i, int(is_z), len(row),
                      *(x for w,m in row for x in (indices[w],m)),
                      rows[i]['available'], rows[i]['roots'], file=stream)
        if grid:
            for w in words:
                cover = boxes(w, bins, grid)
                print(len(cover), file=stream)
                for joint in cover:
                    print(*joint, file=stream)
    return words, [r for r in rows if r['roots']]


def read_maps(path, words, jobs, records):
    rooted = 0
    with path.open() as stream:
        for line in stream:
            j, *faces = line.split()
            if not 0 <= int(j) < len(jobs):
                raise RuntimeError('invalid job in closed map')
            job = jobs[int(j)]
            inv = job['inventory']
            surface = []
            degree = Counter()
            for f in faces:
                corners = [tuple(map(int, x.split('/'))) for x in f.split(',')]
                degree.update(v for v,_ in corners)
                surface.append(([v for v,_ in corners], [int(words[w][0]) for _,w in corners]))
            record = output_map(surface)
            actual = Counter(f['type'] for f in record['faces'])
            if (any(actual[k]!=inv.get(k,0) for k in 'TRP') or actual['Z']<2
                or actual['Z']+actual['A']!=inv['Z']+inv.get('A',0)
                or Counter(degree.values()) != Counter(dict(enumerate(job['histogram'],3)))):
                raise RuntimeError('map inconsistent with inventory or vertex degrees')
            if job['grouped'] or actual['Z']==inv['Z']:
                register_surface(records, record)
            rooted += 1
            job['rooted'] += 1
    return rooted


def sew(folder, worker, jobs, bins, grid, node_limit, records):
    table, maps = folder/'table', folder/'maps'
    words, roots = write_table(table, jobs, bins, grid)
    cmd = [worker, table, '0', str(len(roots)-1), str(node_limit), maps]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(f'worker failed ({proc.returncode}): {proc.stderr}')
    lines = [line.split() for line in proc.stdout.splitlines()]
    if [int(line[0]) for line in lines] != list(range(len(roots))):
        raise RuntimeError('missing root verdict')
    counts = Counter()
    for row, line in zip(roots, lines):
        i, nodes, rooted, done, seconds, active, cut, weighted, rejects = line
        active, cut = int(active), int(cut)
        if active != row['roots'] or cut & ~active or int(done) != int(not cut):
            raise RuntimeError('inconsistent per-job root verdict')
        counts.update(roots=1, job_roots=active.bit_count(), open_roots=cut.bit_count(),
                      nodes=int(nodes), rooted=int(rooted), weighted_nodes=int(weighted),
                      fold_rejects=int(rejects), worker_seconds=float(seconds))
        while cut:
            bit = cut & -cut
            jobs[bit.bit_length()-1]['open_roots'].append(row['fans'])
            cut -= bit
    if read_maps(maps, words, jobs, records) != counts['rooted']:
        raise RuntimeError('missing closed map')
    return counts


def census(folder, worker, requests, bins=32, grid=32, batch_size=64, node_limit=0,
           metric_ms=10000, menu_cache=None, angular_only=False):
    """Each request is ((T,R,A,Z,P), grouped). For grouped use A=U-2, Z=2."""
    if not 1 <= batch_size <= 64 or not 2 <= bins <= 128 or min(grid, node_limit, metric_ms)<0:
        raise ValueError('invalid search limits')
    start = monotonic()
    records, pending, jobs = {}, [], []
    totals = Counter()
    sewing = 0.0
    batches = 0

    def flush():
        nonlocal sewing, batches
        if not pending:
            return
        before = monotonic()
        totals.update(sew(folder, worker, pending, bins, grid, node_limit, records))
        for job in pending:
            del job['rows']
        pending.clear()
        sewing += monotonic()-before
        batches += 1

    requests = list(dict.fromkeys(requests))
    for budget, grouped in requests:
        inv = {k:n for k,n in zip('TRAZP',budget) if n}
        table = CollarTable(inv)
        _, domains = filtered_menu(table, bins, cache_dir=menu_cache)
        rows = pack(domains)
        darts = 2*(table.vertices+sum(inv.values())-2)
        menus = {}
        for hist in degree_histograms(table.vertices, darts):
            # With no fixed charged stars, prepare only asks whether a
            # single face can fit. Its largest multiplicity is five.
            key = tuple(min(5,n) for n in hist)
            if key not in menus:
                eligible, _, _, nroots = prepare(rows, key, inv, grouped, None)
                menus[key] = eligible, nroots
            eligible, nroots = menus[key]
            job = dict(inventory=inv, grouped=grouped, histogram=hist,
                       roots=nroots, open_roots=[], rooted=0)
            jobs.append(job)
            if nroots:
                job['rows'] = eligible
                pending.append(job)
                if len(pending) == batch_size:
                    flush()
    flush()
    geometry = monotonic()
    maps = [records[k] for k in sorted(records)]
    if not angular_only:
        maps = [evaluate(m, bins, metric_ms) for m in maps]
    statuses = Counter(m['decision']['status'] for m in maps if 'decision' in m)
    if totals['job_roots'] != sum(j['roots'] for j in jobs):
        raise RuntimeError('missing mandatory root')
    scope = [dict(T=t, R=r, U=a+z, P=p) if grouped else dict(T=t, R=r, A=a, Z=z, P=p)
             for (t,r,a,z,p), grouped in requests]
    return dict(inventories=len(requests), scope=scope, jobs=len(jobs), batches=batches,
                batch_size=batch_size, bins=bins, grid=grid, workers=1,
                per_root_node_limit=node_limit, metric_ms=metric_ms, histograms=jobs,
                collar_seconds=round(geometry-start-sewing,4), sewing_seconds=round(sewing,4),
                geometry_seconds=round(monotonic()-geometry,4),
                worker_seconds=round(totals['worker_seconds'],6),
                roots=totals['roots'], job_roots=totals['job_roots'],
                open_roots=totals['open_roots'], nodes=totals['nodes'],
                weighted_nodes=totals['weighted_nodes'], fold_rejects=totals['fold_rejects'],
                rooted=totals['rooted'], sewing_exhausted=not totals['open_roots'],
                candidate_maps=len(maps), decisions=statuses,
                exhausted=not (totals['open_roots'] or statuses['unknown'] or angular_only),
                maps=maps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--budget', action='append', default=[], metavar='T,R,U,P')
    parser.add_argument('--exact', action='append', default=[], metavar='T,R,A,Z,P')
    parser.add_argument('--through', type=int)
    parser.add_argument('--bins', type=int, default=128, help='cosine intervals per edge (2 to 128)')
    parser.add_argument('--grid', type=int, help='subdivisions per link parameter, defaults to bins')
    parser.add_argument('--batch-size', type=int, default=64)
    parser.add_argument('--node-limit', type=int, default=0)
    parser.add_argument('--metric-ms', type=int, default=60000)
    parser.add_argument('--angular-only', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--menu-cache', type=Path)
    parser.add_argument('--worker', type=Path)
    args = parser.parse_args()
    if args.grid is None:
        args.grid = args.bins
    if not 2 <= args.bins <= 128 or not 1 <= args.batch_size <= 64 or min(
            args.grid, args.node_limit, args.metric_ms) < 0:
        parser.error('invalid fold resolution, batch size or search limit')
    if args.through is not None:
        if args.budget or args.exact or not 4 <= args.through <= 60:
            parser.error('use --through 4..60 alone')
        requests = [(b,True) for v,b in inventories() if v<=args.through and b[3]==2]
    else:
        requests = []
        try:
            for arg in args.budget:
                t,r,u,p = map(int, arg.split(','))
                requests.append(((t,r,u-2,2,p), True))
            for arg in args.exact:
                t,r,a,z,p = map(int, arg.split(','))
                requests.append(((t,r,a,z,p), False))
        except ValueError:
            parser.error('expected --budget T,R,U,P or --exact T,R,A,Z,P')
        # Restrict the arithmetic check to requested vertex/pentagon counts.
        strata = {(2+(t+3*p)//2+r+a+z,p) for (t,r,a,z,p),_ in requests}
        valid = {b for v,p in strata if 4<=v<=60 and 0<=p<=12 for _,b in inventories(v,p)}
        if not requests or any(b not in valid for b,_ in requests):
            parser.error('specify at least one valid pass Z inventory')
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        worker = args.worker.resolve() if args.worker else compile_worker(folder, args.bins)
        result = census(folder, worker, requests, args.bins, args.grid, args.batch_size,
                        args.node_limit, args.metric_ms, args.menu_cache, args.angular_only)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile('w', dir=args.output.parent, delete=False) as stream:
        json.dump(result, stream, separators=(',',':'))
        stream.write('\n')
    Path(stream.name).replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k not in ('maps','histograms','scope')}, indent=2))
    return 0 if result['exhausted'] or (args.angular_only and result['sewing_exhausted']) else 2


if __name__ == '__main__':
    raise SystemExit(main())
