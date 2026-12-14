"""Metric representatives for the 834 non-frame types without pentagon contacts.

Run python3.10 research/parquet_empty_nonframe.py from CRP. Reconstruct the
angle-labelled maps from the Atlas register including both inverse rounds.
Solve numerically for oriented face frames and use the balanced length solver
for the sole closed mask on each ordinary core. Audit supporting planes, face
cycles, angle words and convexity independently of the closure equations.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from parquet_pass_b_saturated_parents import remove_caps, unsaturate, map_code
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_wheel_catalogue import DATA, CoreTopology
from parquet_wheel_realizations import audit, coordinates, frames, fit, local_tangents, spectral_start
from scipy.spatial.transform import Rotation

FRAME_GROUPS = {'Box with diagonal cuts', 'Two reflected cubic frames',
                'Reflected frames plus equatorial planes'}


def load_cores():
    src = DATA / 'parquet-atlas-remainder'
    with (src / 'ordinary-cores.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream)
                if r['shape'] == '23' and r['empty_subgroup'] not in FRAME_GROUPS]
    assert len(rows) == len({r['core'] for r in rows}) == 834
    assert len({r['template'] for r in rows}) == 583
    with gzip.open(src / 'templates-and-inverses.json.gz', 'rt') as stream:
        archive = json.load(stream)
    for row in rows:
        tid, steps = archive['from_template_to_core'][row['core']]
        code = tuple(map(tuple, archive['templates'][tid]))
        assert tid == row['template'] == fingerprint(code)
        for step in steps:
            code = unsaturate(code, step['open_pairs'])
            if step['remove_cap_faces']:
                code, _ = remove_caps(CoreTopology(code), step['remove_cap_faces'])
        assert row['core'] == fingerprint(code)
        assert row['types'] == '1'
        yield row, code


def get_frames(t):
    try:
        return frames(t)
    except ArithmeticError:
        pass
    side = local_tangents(t)
    rng = np.random.default_rng(348941)
    for sigma in (.08, .21, .39, .71):
        for dual in (True, False):
            base = spectral_start(t, side, dual)
            for _ in range(6):
                jitter = rng.normal(0., sigma, (len(t.faces), 3))
                frame = fit(t, side, Rotation.from_rotvec(jitter).as_matrix() @ base)
                if frame is not None:
                    return frame
    raise ArithmeticError('Solver failed')


def make_model(t):
    assert not t.optional
    frame = get_frames(t)
    xyz = coordinates(t, frame, [0])
    audit(t, frame, xyz, [0])
    index = {p: i for i, p in enumerate(t.points)}
    faces = [[[index[t.origin[d]] for d in f], [t.label[d] for d in f]] for f in t.faces]
    return dict(v=xyz[0].tolist(), f=faces)


def dimers():
    """At the two isolated four-dimer folds use the archived exact witnesses."""
    from flint import ctx
    from parquet_hp_outer import ball
    from parquet_sixty_q27_exact_read import read_exact
    result = {}
    for bracelet in ('TTTT', 'ZZZZ'):
        with gzip.open(DATA / f'parquet-c8-dimer-grown-{bracelet}.json.gz', 'rt') as stream:
            (uid, src), = json.load(stream)['models'].items()
        with ctx.workprec(160):
            xyz = np.array([[float(ball(read_exact(u))) for u in p['xyz']] for p in src['vertices']])
        xyz -= xyz.mean(axis=0)
        index = {p['id']: i for i, p in enumerate(src['vertices'])}
        faces = [[[index[v] for v in ring], w] for ring, w in src['faces']]
        result[uid] = dict(v=xyz.tolist(), f=faces)
    return result


def verify(model):
    xyz = np.array(model['v'])
    assert np.max(np.abs(xyz.mean(axis=0))) < 1e-8
    slack, planar, angle = np.inf, 0., 0.
    for ring, word in model['f']:
        ps = xyz[ring]
        sides = np.roll(ps, -1, axis=0) - ps
        norm = np.linalg.norm(sides, axis=1)
        assert np.min(norm) > 1e-6
        unit = sides / norm[:, None]
        prev = np.roll(unit, 1, axis=0)
        turn = (prev * unit).sum(axis=1)
        angle = max(angle, np.max(np.abs(turn - np.cos(2 * np.pi / np.array(word)))))
        normals = np.cross(prev, unit)
        n = normals.mean(axis=0)
        n /= np.linalg.norm(n)
        assert np.min(normals @ n) > 1e-6
        dist = (ps[0] - xyz) @ n
        slack = min(slack, np.min(np.delete(dist, ring)))
        planar = max(planar, np.max(np.abs(dist[ring])))
    assert slack > 1e-7 and planar < 1e-8 and angle < 1e-8, (slack, planar, angle)
    return slack, planar, angle


def export(path):
    models = {}
    mn, p, a = np.inf, 0., 0.
    groups = Counter()
    fails = []
    exceptional = dimers()
    for i,(r, code) in enumerate(load_cores(), 1):
        try:
            model = exceptional.pop(r['core'], None) or make_model(CoreTopology(code))
            assert map_code(model['f'], None) == code
            slack, planar, angle = verify(model)
        except Exception as exc:
            print('Failure', r['core'], r['empty_subgroup'], repr(exc), flush=True)
            fails.append(r['core'])
            continue
        mn, p, a = min(mn, slack), max(p, planar), max(a, angle)
        groups[r['empty_subgroup']] += 1
        models[r['core']] = model
        if i % 100 == 0:
            print('Scanned', i, 'solved', len(models), flush=True)
    print('Solved', len(models), 'failed', len(fails), 'minimum slack', mn,
          'max plane residual', p, 'max cosine error', a, groups)
    assert len(models) == 834 and not fails and not exceptional
    path.write_text(json.dumps(models, separators=(',', ':'), allow_nan=False))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, default=DATA.parent / 'tmp/empty-nonframe.json')
    export(cli.parse_args().out)
