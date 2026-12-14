"""Enumerate one pass Z inventory by adding vertices to unfinished face paths.

Example: python3.10 research/z_universal/comparison/vertex_growth.py \
    --T 6 --R 7 --U 10 --bins 32 --output output/z-universal/vertex-growth-22-32.json

U fixes the sum A+Z, with at least two trapezoids. Use --Z and --A instead
to select the split. The program constructs the collar list from the angles.
A node cutoff or an unknown geometric decision keeps the inventory open.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory, NamedTemporaryFile
from time import monotonic

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from collar_search import output_map, register_surface
from collars import CollarTable, pack
from eight_neighborhood import options
from face_budgets import inventories
from global_collar_menu import filtered_menu
from implicit_profiles import charge, degree_histograms, prepare
from pass_z import evaluate


def compile_worker(folder, bins=32):
    binary = folder / 'vertex-growth'
    compiler = shlex.split(os.environ.get('CXX', 'c++'))
    if bins > 64:
        compiler.append('-DWIDE_FOLDS')
    subprocess.run([*compiler, '-O3', '-std=c++17', HERE/'vertex_growth.cpp',
                    '-o', binary], check=True)
    return binary


def write_table(path, rows, histogram, inventory):
    # Each directed presentation has the sector and OUTGOING fold at each corner.
    directed = [sorted(options(row)) for row in rows]
    words = sorted({w[i:] + w[:i] for group in directed for row in group
                    for w, _ in row for i in range(len(w))})
    indices = {w:i for i,w in enumerate(words)}
    u = inventory.get('A',0) + inventory['Z']
    p = inventory.get('P',0)
    available = (*histogram, 3*inventory.get('T',0)+2*u, 4*inventory.get('R',0),
                 5*p, 2*u, 24-2*p)
    with path.open('w') as stream:
        print(len(words), sum(map(len, directed)), file=stream)
        print(*available, file=stream)
        for w in words:
            degree = [int(len(w)==d) for d in range(3,6)]
            print(indices[w[1:]+w[:1]], indices[w[-1:]+w[:-1]], len(w),
                  *degree, *(w.count(c) for c in '3456'), charge(w), file=stream)
        for i,group in enumerate(directed):
            for row in group:
                is_z = len(row)==4 and row[0][0][0]!=row[2][0][0]
                print(i, int(is_z), len(row),
                      *(x for w,m in row for x in (indices[w],m)), file=stream)
    return words


def sew(folder, worker, rows, histogram, inventory, grouped, node_limit, records):
    # The same per-degree menus and mandatory root choices as the face search.
    eligible, _, _, roots = prepare(rows, histogram, inventory, grouped, None)
    stats = dict(histogram=histogram, roots=roots, open_roots=[], nodes=0, rooted=0)
    if not roots:
        return stats
    table, maps = folder/'table', folder/'maps'
    words = write_table(table, eligible, histogram, inventory)
    command = [worker, table, '0', str(roots-1), str(node_limit), maps]
    result = subprocess.run(command, capture_output=True, text=True, check=True)
    lines = [line.split() for line in result.stdout.splitlines()]
    if [int(line[0]) for line in lines] != list(range(roots)):
        raise RuntimeError('missing root verdict')
    stats['open_roots'] = [int(line[0]) for line in lines if int(line[3])!=1]
    stats['nodes'] = sum(int(line[1]) for line in lines)
    stats['worker_seconds'] = round(sum(float(line[4]) for line in lines), 6)
    with maps.open() as stream:
        for line in stream:
            stats['rooted'] += 1
            surface = []
            for f in line.split():
                corners = [tuple(map(int, x.split('/'))) for x in f.split(',')]
                surface.append(([v for v,_ in corners], [int(words[w][0]) for _,w in corners]))
            record = output_map(surface)
            actual = Counter(f['type'] for f in record['faces'])
            if (any(actual[k]!=inventory.get(k,0) for k in 'TRP') or actual['Z']<2
                or actual['Z']+actual['A']!=inventory['Z']+inventory.get('A',0)
                or len({v for face,_ in surface for v in face})!=sum(histogram)):
                raise RuntimeError('map inconsistent with inventory')
            if grouped or actual['Z']==inventory['Z']:
                register_surface(records, record)
    if stats['rooted'] != sum(int(line[2]) for line in lines):
        raise RuntimeError('missing closed map')
    return stats


def census(folder, worker, inventory, grouped=True, bins=32, node_limit=0, metric_ms=10000,
           menu_cache=None, angular_only=False):
    start = monotonic()
    inventory = {k:n for k,n in inventory.items() if n}
    table = CollarTable(inventory)
    _, domains = filtered_menu(table, bins, cache_dir=menu_cache)
    rows = pack(domains)
    records = {}
    darts = 2*(table.vertices + sum(inventory.values()) - 2)
    sewing = monotonic()
    jobs = [sew(folder, worker, rows, hist, inventory, grouped, node_limit, records)
            for hist in degree_histograms(table.vertices, darts)]
    geometry = monotonic()
    maps = [records[k] for k in sorted(records)]
    if not angular_only:
        maps = [evaluate(m, bins, metric_ms) for m in maps]
    statuses = Counter(m['decision']['status'] for m in maps if 'decision' in m)
    open_roots = sum(len(job['open_roots']) for job in jobs)
    budget = dict(inventory)
    if grouped:
        budget['A+Z'] = budget.pop('A',0) + budget.pop('Z')
    return dict(vertices=table.vertices, counts=budget, bins=bins, workers=1,
                per_root_node_limit=node_limit, metric_ms=metric_ms, histograms=jobs,
                collar_seconds=round(sewing-start,4), sewing_seconds=round(geometry-sewing,4),
                geometry_seconds=round(monotonic()-geometry,4),
                roots=sum(job['roots'] for job in jobs), open_roots=open_roots,
                nodes=sum(job['nodes'] for job in jobs), sewing_exhausted=(open_roots==0),
                candidate_maps=len(maps), decisions=statuses,
                exhausted=not (open_roots or statuses['unknown'] or angular_only), maps=maps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in 'TRPA':
        parser.add_argument('--'+k, type=int, default=0)
    split = parser.add_mutually_exclusive_group(required=True)
    split.add_argument('--U', type=int)
    split.add_argument('--Z', type=int)
    parser.add_argument('--bins', type=int, default=32)
    parser.add_argument('--node-limit', type=int, default=0)
    parser.add_argument('--metric-ms', type=int, default=10000)
    parser.add_argument('--angular-only', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    grouped = args.U is not None
    if grouped and args.A:
        parser.error('choose --U or the exact split --A and --Z')
    budget = (args.T, args.R, args.U-2 if grouped else args.A, 2 if grouped else args.Z, args.P)
    if min(*budget, args.node_limit, args.metric_ms)<0 or budget[3]<2 or not 2<=args.bins<=64:
        parser.error('invalid counts or search limits')
    if not any(b==budget for _,b in inventories()):
        parser.error('inventory is outside the pass Z arithmetic domain')
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        result = census(folder, compile_worker(folder), dict(zip('TRAZP',budget)), grouped,
                        args.bins, args.node_limit, args.metric_ms, angular_only=args.angular_only)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile('w', dir=args.output.parent, delete=False) as stream:
        json.dump(result, stream, separators=(',',':'))
        stream.write('\n')
    Path(stream.name).replace(args.output)
    print(json.dumps({k:v for k,v in result.items() if k not in ('maps','histograms')}, indent=2))
    return 0 if result['exhausted'] or (args.angular_only and result['sewing_exhausted']) else 2


if __name__ == '__main__':
    raise SystemExit(main())
