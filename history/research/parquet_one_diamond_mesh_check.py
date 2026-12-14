"""Independent audit of the one-diamond model assets against the illustrated register.

Run python3.10 research/parquet_one_diamond_mesh_check.py [directory].
The directory contains one-data.js and one/1.json through one/83.json.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from parquet_one_diamond import DISK, EDGES, catalogue, face_map, forms
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint

ROOT = Path(__file__).resolve().parents[1]


def select(names, mask):
    assert 0 <= mask < (1 << len(names))
    return tuple(sorted(x for i, x in enumerate(names) if mask >> i & 1))


def image(p, items):
    return tuple(sorted(''.join(sorted(p[i] for i in word)) for word in items))


def vertex_keys(faces):
    """The set of incident facets uniquely identifies any given vertex."""
    incident = defaultdict(list)
    directed = set()
    for i, (ring, angles) in faces.items():
        assert len(set(ring)) == len(ring) == len(angles) >= 3
        for k, x in enumerate(ring):
            incident[x].append(i)
            pair = x, ring[k-1]
            assert pair not in directed
            directed.add(pair)
    assert directed == {(b, a) for a, b in directed}
    assert len(incident) - len(directed)//2 + len(faces) == 2
    assert all(len(a) >= 3 for a in incident.values())
    return {i: tuple(sorted(row)) for i, row in incident.items()}


def compare(actual, expected):
    """Compare labelled cyclic face words up to vertex renaming and global reversal."""
    assert actual.keys() == expected.keys()
    a, b = vertex_keys(actual), vertex_keys(expected)
    inverse = {key: i for i, key in b.items()}
    assert len(inverse) == len(b) == len(a) == len(set(a.values()))
    perm = {i: inverse[key] for i, key in a.items()}
    orientation = None
    for i, (va, wa) in actual.items():
        vb, wb = expected[i]
        assert len(va) == len(vb)
        j = vb.index(perm[va[0]])
        if orientation is None:
            orientation = 1 if vb[(j+1) % len(vb)] == perm[va[1]] else -1
        for k, v in enumerate(va):
            r = (j+orientation*k) % len(vb)
            assert (perm[v], wa[k]) == (vb[r], wb[r]), (i, va, wa, vb, wb)
    return a


def check_actions(t, f, disks):
    """Validate every reference symmetry, including its action off the diamond."""
    letters, nodes = f['letters'], f['faces']
    by_face = dict(zip(nodes, letters))
    mapping = {}
    assert t['group'][0] == list(range(len(disks)))
    for perm in t['group']:
        p = {c: by_face[perm[v]] for c, v in zip(letters, nodes)}
        key = ''.join(p.values())
        assert key not in mapping
        mapping[key] = p, perm
        compare({perm[i]: g for i, g in disks.items()}, disks)
    assert set(mapping) == set(f['symmetries'])
    return mapping.values()


def unpack(model, active, perm):
    """Contract exactly the unselected sites, keeping original face identifiers."""
    replace = {b: a for i, a, b in model['sites'] if not active >> i & 1}
    faces = {}
    for i, vs, w in model['faces']:
        ring, word = [], []
        reduced = [replace.get(v, v) for v in vs]
        for j, v in enumerate(reduced):
            y, z = reduced[j-1], reduced[(j+1) % len(vs)]
            assert y != v or z != v
            if y == v:
                assert w[j] == 6 and w[j-1] == 6
                continue
            ring.append(v)
            word.append(3 if v == z else w[j])
        assert perm[i] not in faces
        faces[perm[i]] = ring, word
    return faces


def check_marks(t, disks, model, active, p, perm, tips, open_edges, faces, stars):
    """Recover tip letters from neighboring faces and site names from the pentagons."""
    nodes = dict(zip(t['labels'], t['nodes']))
    labels = {v: k for k, v in nodes.items()}
    assert {labels[perm[i]] for i, v in model['tips']} == set(tips)
    assert len(tips) == len(model['tips'])
    for i, v in model['tips']:
        cap = perm[i]
        ring = set(disks[cap][0])
        want = sorted(j for j in faces if len(ring.intersection(disks[j][0])) == 2)
        assert len(want) == 5 and tuple(want) == stars[v]
        assert all(faces[j][1][faces[j][0].index(v)] == 3 for j in want)
    got = set()
    for site, a, b in model['sites']:
        x, y = (p[t['labels'][n]] for n in t['edges'][site])
        key = ''.join(sorted([x, y]))
        assert key not in got
        got.add(key)
        left, right = set(faces[nodes[x]][0]), set(faces[nodes[y]][0])
        if active >> site & 1:
            assert key in open_edges and left.isdisjoint(right)
            assert (a in left and b in right) or (a in right and b in left)
            assert len(stars[a]) == len(stars[b]) == 3
            common = set(stars[a]) & set(stars[b])
            assert len(common) == 2
            for j in common:
                cycle, angles = faces[j]
                u, v = cycle.index(a), cycle.index(b)
                assert abs(u-v) in (1, len(cycle)-1)
                assert angles[u] == angles[v] == 6
        else:
            assert key not in open_edges and left.intersection(right) == {a}
            assert len(stars[a]) == 4 and b not in stars
    assert got == {e for e in EDGES[t['shape']].split() if set(e).isdisjoint(tips)}


def coordinates(m):
    basis, weights = map(np.asarray, (m['basis'], m['weights']))
    pts = weights @ basis if weights.size else basis
    assert np.isfinite(pts).all() and len(pts) == len(m['info'])
    return pts.reshape(len(pts), -1, 3)


def metric(xyz, faces, model, mask, stats):
    """Test compressed numeric meshes on the active vertex set, in either handedness."""
    uniq = sorted({v for vs, w in faces.values() for v in vs})
    for site, a, b in model['sites']:
        distance = np.linalg.norm(xyz[a] - xyz[b])
        if mask >> site & 1:
            assert distance > 1e-6
        else:
            assert distance < 1e-7
    u = [v for vs, _ in faces.values() for v in vs]
    prev = [v for vs, _ in faces.values() for v in vs[-1:] + vs[:-1]]
    nxt = [v for vs, _ in faces.values() for v in vs[1:] + vs[:1]]
    angles = np.array([k for _, w in faces.values() for k in w])
    a, b = xyz[prev] - xyz[u], xyz[nxt] - xyz[u]
    a /= np.linalg.norm(a, axis=1)[:, None]
    b /= np.linalg.norm(b, axis=1)[:, None]
    error = np.max(abs(np.sum(a*b,axis=1) + np.cos(2*np.pi/angles)))
    assert error < 1e-6
    stats['max_cos_error'] = max(stats['max_cos_error'], float(error))
    oriented = np.cross(a, b)
    oriented /= np.linalg.norm(oriented, axis=1)[:, None]
    lengths = [len(vs) for vs, w in faces.values()]
    start = np.cumsum([0] + lengths)[:-1]
    inc = np.zeros((len(faces), len(xyz)), dtype=bool)
    inc[np.repeat(np.arange(len(faces)), lengths), u] = True
    z = oriented[start]
    delta = z @ xyz[uniq].T - np.sum(z*xyz[np.array(u)[start]],axis=1)[:,None]
    on = inc[:, uniq]
    in_plane = np.max(abs(delta[on]))
    slack = delta[~on] * np.sign(delta[~on][0])
    assert in_plane < 1e-6 and np.min(slack) > 1e-6, (in_plane, min(slack))
    assert np.min(np.sum(z.repeat(lengths,axis=0)*oriented,axis=1)) > .999999
    stats['max_plane_error'] = max(stats['max_plane_error'], float(in_plane))
    stats['min_slack'] = min(stats['min_slack'], float(min(slack)))


def audit(path):
    script = (path/'one-data.js').read_text().strip()
    assert script.startswith('const OneData = ')
    data = json.loads(script.split('=', 1)[1].rstrip(';'))
    ref = forms()
    expected = list(catalogue(ref))
    assert len(data) == len(ref) == 83
    with open(ROOT/'output/parquet-one-diamond.csv') as stream:
        rows = list(csv.DictReader(stream))
    with gzip.open(ROOT/'output/parquet-construction-roots.json.gz', 'rt') as stream:
        later = json.load(stream)['types']
    states, ids, cores = {}, set(), set()
    stats = {'max_cos_error': 0, 'max_plane_error': 0, 'min_slack': float('inf')}
    counts, passes = Counter(), Counter()
    i, n = 0, 0
    for k, (t, f) in enumerate(zip(data, ref), 1):
        assert t['id'] == f['form_id'] and k == f['form']
        assert t['labels'] == f['letters'] and t['nodes'] == f['faces']
        for key in ('template', 'shape', 'xy', 'outer', 'maximal', 'eligible', 'full_only'):
            assert t[key] == f[key]
        disks = dict(enumerate(DISK + f['complement']))
        compare(dict(enumerate(t['faces'])), disks)
        actions = check_actions(t, f, disks)
        edges = EDGES[f['shape']].split()
        assert len(t['points']) == len(t['edges']) == len(edges)
        for j, (a, b) in enumerate(t['edges']):
            assert edges[j] == t['labels'][a] + t['labels'][b]
            va, vb = [set(disks[t['nodes'][h]][0]) for h in (a,b)]
            assert va & vb == {t['points'][j]}
        records = json.loads((path/'one'/f'{k}.json').read_text())
        assert len(records) == len(t['cores'])
        for c, model in zip(t['cores'], records):
            i += 1
            s = select(t['labels'], c['tips'])
            assert model['id'] == fingerprint(map_code(face_map(f, s, ()), None))
            assert model['id'] not in cores
            cores.add(model['id'])
            rule = f['conditions'].get(''.join(s))
            if rule:
                assert [list(select(edges, m)) for m in c['alternating']] == rule[1:]
                if rule[0] == 'hit':
                    assert c['positive'] == c['alternating'][:1] and not c['pairs']
                else:
                    assert c['pairs'] == [c['alternating']] and not c['positive']
            else:
                assert not c['alternating'] and not c['positive'] and not c['pairs']
            xyz = coordinates(model)
            assert len(c['masks']) == len(xyz)
            for j, m in enumerate(c['masks']):
                o = select(edges, m)
                assert expected[n] == (i, f, s, o)
                row = rows[n]
                n += 1
                assert list(row.values()) == list(map(str, [n, f['shape'], f['template'], k,
                                                             i, ''.join(s), ' '.join(o)]))
                uid, sector = model['info'][j]
                assert uid not in ids and sector == later.get(uid, {'sector':'B'})['sector']
                ids.add(uid)
                passes[sector] += 1
                counts[f['shape']] += 1
                for index, (p, perm) in enumerate(actions):
                    tips = image(p, s)
                    openings = image(p, o)
                    assert states.setdefault((k,tips,openings),n) == n
                    fs = face_map(f, tips, openings)
                    caps = {t['nodes'][t['labels'].index(x)] for x in tips}
                    want = dict(zip(sorted(disks.keys()-caps), fs))
                    model_faces = unpack(model, m, perm)
                    stars = compare(model_faces, want)
                    check_marks(t, disks, model, m, p, perm, tips, openings, model_faces, stars)
                    if index == 0:
                        assert uid == fingerprint(map_code(fs, None))
                        metric(xyz[j], model_faces, model, m, stats)
    assert len(cores) == i == 446
    assert n == len(expected) == len(rows) == len(ids) == 4185
    assert len(states) == 5446
    assert passes == {'B':4028,'Z':117,'C4':3,'C10':12,'C6':24,'C5':1}
    assert counts == {4:2029,5:1320,6:742,7:94}
    print(f'{i} cores, {n} types, {len(states)} labelled states.')
    print('Shapes', dict(counts))
    print('First passes', dict(passes))
    print('Realization audit', stats)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('path', type=Path, nargs='?', default=ROOT/'tmp/one-dist')
    audit(parser.parse_args().path)
