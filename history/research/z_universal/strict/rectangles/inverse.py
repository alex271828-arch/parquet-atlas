"""Invert an open rectangle strip ending at two trapezoid short bases.

Start with all augmented four-source parents. Precompute directed paths whose
transverse vector is fixed by the first cut triangle. There is no strip length
bound or catalogue input. The two stages must be tested for lengths together.
"""
import argparse
import json
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import monotonic

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "openings"))
from canon import key
from compare import audit
from direct import direct_length_test
from grow import compatible_maps, describe, expand
from lengths import OpeningLengths
from links import State, domains, geometry, times
from orbits import Orbits
from sources import MODELS, Q, checked, choices, dot, sub


def ring(turns, v, start):
    rays, faces, sectors = [], [], []
    x = start
    while x not in rays:
        rays.append(x)
        f, a, x = turns[v][x]
        faces.append(f)
        sectors.append(a)
    assert x == start and len(rays) == len(turns[v])
    return rays, faces, sectors


def trace(faces, coords, normals, turns, start, following):
    """The face traversing each directed path edge goes to copy 0."""
    def ray(v, x):
        size = 2 if min(v, x) >= 100 else 1
        return times(Q(1, size), sub(coords[x], coords[v]))

    states = {}
    v, neighbor = start, following
    while v not in states:
        rays, fs, labels = ring(turns, v, neighbor)
        end = labels == [3] * 5
        if end:
            f = fs[2]
            if len(faces[f][0]) != 3:
                return
            # Looking along ray 0 at the other endpoint reverses copies.
            side = int(v != start)
            pairs = [(side, side)] * 2 + [(1 - side, side)] + [(1 - side, 1 - side)] * 2
            w = sub(ray(v, rays[3]), ray(v, rays[2]))
            if not side:
                direction = w
                assert dot(w, w) == 1
            elif direction != times(-1, w):
                return
            tips = (f,)
        else:
            if labels not in ([3, 5, 5, 3], [5, 3, 3, 5]):
                return
            pairs = [(1, 1)] * 2 + [(0, 0)] * 2
            tips = ()
            if dot(direction, ray(v, rays[2])) != 0:
                return
        if dot(direction, ray(v, rays[0])) != 0:
            return
        for f, (a, b) in zip(fs, pairs):
            z = dot(direction, normals[f])
            if not (z == 0 if a != b else z < 0 if a == 0 else z > 0):
                return
        states[v] = State(dict(zip(fs, pairs)), {}, tips)
        if v == start:
            v, neighbor = following, v
        elif end:
            if v > start and tips != states[start].tips:
                return states
            return
        else:
            v, neighbor = rays[2], v


def solve(job):
    name, sites = job
    result, invalid = checked(name, sites)
    if invalid:
        raise ValueError((name, sites, invalid))
    faces, coords = result
    normals, turns = geometry(faces, coords)
    counts = Counter(parents=1)
    out = []
    group = Orbits(faces)
    options = metric = None
    for start in sorted(x for x in coords if x >= 100):
        for following in turns[start]:
            split = trace(faces, coords, normals, turns, start, following)
            if not split:
                continue
            path = tuple(split)
            length = len(path) - 1
            counts['paths'] += 1
            counts[f'paths_{length}'] += 1
            if options is None:
                metric = OpeningLengths(faces)
                options = domains(faces, coords)
                options = {x: [s for s in row if all(mark[0][2] != 'R' for mark in s.marks.values())]
                           for x, row in options.items()}
            fixed = {x: [s for s in options[x] if not s.tips and not s.marks] for x in path}
            rectangle_strips = tuple((min(x,y), max(x,y), 'R') for x,y in zip(path, path[1:]))
            for row in compatible_maps(faces, options | fixed):
                new_row = row | split
                tips, strips = describe(new_row)
                new_strips = strips + rectangle_strips
                counts['labelled'] += 1
                if not group.first(tips, new_strips):
                    continue
                counts['orbits'] += 1
                fs = expand(faces, new_row, new_strips)
                p, u, has_r = audit(fs)
                assert p + u == 10 and has_r
                positive = direct_length_test(fs, all_edges(fs))
                cert = metric.certificate(tips, new_strips)
                if cert['feasible'] != positive:
                    raise ArithmeticError("inconsistent positive-length decisions")
                if not positive:
                    counts['rejected'] += 1
                    continue
                counts['positive'] += 1
                parent = expand(faces, row, strips)
                out.append(dict(source=name, sites=sites, path=path, p=p, u=u,
                                tips=tips, strips=new_strips, faces=fs,
                                components=cert['components'], positive_pairs=cert['positive_pairs'],
                                parent_code=key(parent),
                                parent_has_z=any(len(w)==4 and w[0]!=w[2] for vs,w in parent),
                                parent_positive=direct_length_test(parent, all_edges(parent))))
    assert len(group.seen) == counts['labelled']
    return counts, out


def all_edges(fs):
    return {(x, y) for vs, w in fs for x, y in zip(vs, vs[1:]+vs[:1]) if x < y}


def run(workers, out):
    start = monotonic()
    jobs = [(name, sites) for name in MODELS for sites in choices(name) if len(sites) >= 2]
    seen = {}
    counts, by_source = Counter(), {name: Counter() for name in MODELS}
    with ProcessPoolExecutor(workers) as pool:
        for (name, sites), (stats, records) in zip(jobs, pool.map(solve, jobs)):
            counts.update(stats)
            by_source[name].update(stats)
            for o in records:
                k = key(o['faces'])
                if k not in seen:
                    seen[k] = o
                    by_source[name]['types'] += 1
    ans = list(seen.values())
    report = dict(total=len(ans), counts=counts, sources=by_source,
                  strip_length=Counter(len(o['path'])-1 for o in ans),
                  p=Counter(o['p'] for o in ans),
                  angular_parents=len({o['parent_code'] for o in ans}),
                  no_z=sum(not o['parent_has_z'] for o in ans),
                  no_lengths=sum(not o['parent_positive'] for o in ans),
                  seconds=round(monotonic()-start,3))
    print(json.dumps(report, indent=2))
    if out:
        out.mkdir(parents=True, exist_ok=True)
        (out/'summary.json').write_text(json.dumps(report, indent=2)+'\n')
        (out/'types.jsonl').write_text(''.join(json.dumps(o, separators=(',', ':'))+'\n' for o in ans))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--output', type=Path)
    cli = parser.parse_args()
    run(cli.workers, cli.output)
