"""Build the sixteen early Parquet Atlas passes, with one address per map.

Run python3.10 research/parquet_prisms_explorer_index.py [--check].
Index in census order by starting face, bare prism, ends, then slab words.
"""
import csv
import hashlib
import io
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon
from shapely.ops import unary_union

from parquet_f_cap_witnesses import canonical_map
from parquet_face_domains import canonical_face
from parquet_prisms_bases import bases
from parquet_prisms_slabs import slabs
from parquet_prisms_walls import walls

OUT = Path(__file__).resolve().parents[1] / 'output'
APP = OUT / 'dodecahedral-explorer' / 'dist'
KINDS = ['Bare right prism', 'Attachments on prism walls', 'Triangular and trapezoidal slabs']
LABELS = ['Bare right prism', 'Wall attachments', 'Slabs']
ENDS = ['flat', 'frustum', 'point', 'vertical ridge', 'horizontal ridge', 'none']
BANDS = ['plain', 'triangle', 'trapezoid']


def unit(v):
    return v / np.linalg.norm(v)


def trim(xyz, angles):
    """Dissect a triangular-grid face by removing its acute corners."""
    assert set(angles) == {3, 6}
    pieces, middle = [], []
    for j, (p, k) in enumerate(zip(xyz, angles)):
        if k == 6:
            middle.append(p)
        else:
            u, v = xyz[j-1]-p, xyz[(j+1) % len(xyz)]-p
            r = min(np.linalg.norm(u), np.linalg.norm(v))/3
            a, b = p + unit(u)*r, p + unit(v)*r
            pieces.append([a, p, b])
            middle.extend([a, b])
    assert len(middle) == 6
    return pieces + [middle]


def check_angles(xyz, labels):
    sides = np.roll(xyz, -1, 0)-xyz
    lengths = np.linalg.norm(sides, axis=1)
    assert min(lengths) > 1.e-7
    dirs = sides / lengths[:, None]
    cosine = np.sum(dirs * np.roll(dirs, 1, 0), axis=1)
    assert np.max(abs(cosine-np.cos(2*np.pi/np.asarray(labels)))) < 1.e-8


def verify_tiles(xyz, tiles, normal):
    u = unit(xyz[1]-xyz[0])
    proj = np.array([u, np.cross(normal, u)]).T
    face = Polygon(xyz @ proj)
    parts = []
    for tile in tiles:
        points = np.array(tile)
        check_angles(points, [len(tile)] * len(tile))
        assert np.max(abs((points-xyz[0]) @ normal)) < 1.e-8
        p = Polygon((points @ proj).round(10))
        assert p.is_valid and p.area > 1.e-8 and p.convex_hull.area-p.area < 1.e-8
        parts.append(p)
    assert abs(sum(p.area for p in parts)-face.area) < 1.e-7
    assert unary_union(parts).symmetric_difference(face).area < 1.e-7


def prepare(t, kind, seed):
    vertices = np.array(t['vertices'])
    center = (vertices.max(0)+vertices.min(0))/2
    faces, angles = t['faces'], t['angles']
    code = canonical_map(list(zip(faces, angles)))
    uid = hashlib.sha256(repr(code).encode('ascii')).hexdigest()
    assert uid == t['hash']
    tiles = dict(t['tiles'])
    assert len(faces) == len(angles)
    darts = Counter()
    for i, (f, w) in enumerate(zip(faces, angles)):
        assert len(f) == len(set(f)) == len(w)
        p = vertices[list(f)]
        check_angles(p, w)
        a, b, c = p[:3]
        normal = unit(np.cross(b-a, c-a))
        distances = (vertices-a) @ normal
        assert np.max(abs(distances[list(f)])) < 1.e-8
        assert max(np.delete(distances, f)) < -1.e-8, (t['pass'], i)
        darts.update(zip(f, f[1:] + f[:1]))
        if len(set(w)) > 1 and i not in tiles:
            tiles[i] = trim(p, w)
        if i in tiles:
            verify_tiles(p, tiles[i], normal)
    assert all(count == 1 and darts[b,a] == 1 for (a,b), count in darts.items())
    assert len(vertices) + len(faces) == len(darts)//2 + 2
    assert {a for a,b in darts} == set(range(len(vertices)))
    assert canonical_face(tuple(angles[0])) == canonical_face(tuple(seed['word']))
    # Favour the attached walls. They sometimes face opposite directions.
    eye = np.array([.47, -.88, .69 if kind != 2 else .94])
    if kind == 1:
        assert len(t['sites']) == len(t['ends']) == len(t['groups'])
        assert list(faces[0]) == list(range(len(faces[0])))
        base = vertices[list(faces[0])]
        sides = [unit(np.cross(base[(i+1)%len(base)]-base[i], [0,0,-1])) for i in t['sites']]
        active = [w for i,w in enumerate(sides) if t['ends'][i] != 'flat'
                  or (i == len(sides)-1 and t['profile'] != 'plain')]
        assert active
        front = active[0]
        if len(active) == 2 and np.dot(*active) > -.9:
            front = unit(sum(active))
        else:
            front = unit(front + .8*np.cross([0,0,1], front))
        eye = front + np.array([0,0,.68])
    def points(p):
        return (np.asarray(p)-center).round(12).tolist()
    return dict(seed=seed['name'], kind=kind, id=uid, eye=eye.round(7).tolist(),
                vertices=points(vertices), faces=faces, angles=angles,
                tiles={i:[points(tile) for tile in pieces] for i,pieces in tiles.items()},
                **{k:t[k] for k in ('bases','sites','ends','groups','profile','band','pattern',
                                    'upper','shrinkingFaces','upperFaces') if k in t and (kind or k=='bases')})


def key(t):
    if t['kind'] == 1:
        return BANDS.index(t['profile']), tuple(map(ENDS.index, t['ends']))
    if t['kind'] == 2:
        return t['pattern'], t['upper']
    return ()


def build():
    passes = json.loads((OUT/'parquet-grand-reconciliation.json').read_text())['passes']
    assert passes[16]['name'] == 'B'
    seeds = {p['name']:dict(name=p['name'], word=p['word'], count=p['types']) for p in passes[:16]}
    with (OUT/'parquet-atlas-remainder/early-passes.csv').open() as stream:
        expected = {r['pass']:[int(r[k]) for k in KINDS] for r in csv.DictReader(stream)}
    assert list(seeds) == list(expected)
    rows = [bases(), walls(), slabs()]
    data, addresses = [], set()
    for name, seed in seeds.items():
        assert sum(expected[name]) == seed['count']
        for k, group in enumerate(rows):
            subset = [prepare(t,k,seed) for t in group if t['pass'] == name]
            assert len(subset) == expected[name][k]
            for t in sorted(subset, key=key):
                addresses.add((name,k,key(t)))
                data.append(t)
    assert len({t['id'] for t in data}) == len(data) == len(addresses) == 155
    assert [len(r) for r in rows] == [16,106,33]
    out = io.StringIO()
    writer = csv.writer(out,lineterminator='\n')
    writer.writerow(['index','pass','base_angle_labels','construction','profile','wall_A','wall_B',
                     'shrinking_panels','upper_band','vertices','edges','faces','type_id'])
    for i,t in enumerate(data,1):
        v, f = len(t['vertices']), len(t['faces'])
        writer.writerow([i,t['seed'],' '.join(map(str,seeds[t['seed']]['word'])),LABELS[t['kind']],
                         t.get('profile',''),*(list(t.get('ends',[]))+['',''])[:2],t.get('pattern',''),
                         t.get('upper',''),v,v+f-2,f,t['id']])
    raw = json.dumps(dict(seeds=list(seeds.values()),types=data),separators=(',',':'),allow_nan=False)
    return {'prisms-data.js':'const PrismData = '+raw+';\n','prisms.csv':out.getvalue()}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for file, text in build().items():
        if '--check' in sys.argv:
            assert (APP/file).read_text() == text, file
        else:
            (APP/file).write_text(text)
        print(file,len(text))
