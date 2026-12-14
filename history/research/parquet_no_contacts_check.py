"""Audit the browser data for No pentagon contacts against the census register.

Run python3.10 research/parquet_no_contacts_check.py [path/to/no-contacts-data.js].
Uses the published vertices and rings directly, independent of the model builders.
"""
from collections import Counter, defaultdict
from itertools import permutations, product
from math import gcd
from pathlib import Path
import argparse
import csv
import json

import numpy as np

from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_sixty_q27_core_geometry import CoreTopology


ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / 'output/parquet-atlas-remainder/ordinary-cores.csv'
DEFAULT = ROOT / 'tmp/no-contacts-data.js'
FRAMES = ('Box with diagonal cuts', 'Two reflected cubic frames',
          'Reflected frames plus equatorial planes')
WORDS = ((3,)*3, (4,)*4, (3,3,6,6), (3,6,3,6), (3,6,6,6,6)) + tuple(
    (n,)*n for n in (5,6,8,10,12,16,20))
GROUPS = (693, 694, 36, 391, 63, 6, 374)
TEMPLATES = (18, 34, 15, 391, 54, 3, 135)


def face_word(w):
    return min(tuple(p[i:]+p[:i]) for p in (w, w[::-1]) for i in range(len(w)))


def branch(row, faces):
    sizes = {len(v) for v,w in faces}
    if 8 in sizes:
        assert 10 not in sizes
        return 3
    if 10 in sizes:
        return 4
    if max(sizes) > 6:
        return 5
    name = row['empty_subgroup']
    return FRAMES.index(name) if name in FRAMES else 6


def reflected(n):
    v = [3*x - 2*sum(n) for x in n]
    return tuple(x//gcd(*v) for x in v)


BOX = set(product((-1,1), repeat=3)) | {
    p for sign in (-1,1) for p in permutations((sign,0,0))}
DOUBLE = BOX | set(map(reflected, BOX))
EXTENDED = DOUBLE | {p for sign in (-1,1) for p in permutations((sign,sign,-2*sign))}


def audit_map(model, row):
    faces = model['f']
    n = len(model['v'])
    assert model['g'] == branch(row,faces)
    tally = Counter(face_word(w) for v,w in faces)
    assert tally.keys() <= set(WORDS)
    counts = [tally[word] for word in WORDS]
    assert counts == model['a'], (counts, model['a'])
    directed = set()
    links = [dict() for _ in range(n)]
    for ring, word in faces:
        assert len(set(ring)) == len(ring) == len(word) >= 3
        for j,p in enumerate(ring):
            assert type(p) is int and 0 <= p < n
            a,b = ring[j-1],ring[(j+1)%len(ring)]
            assert (p,b) not in directed and a not in links[p]
            directed.add((p,b))
            links[p][a] = b
    assert directed == {(b,a) for a,b in directed}
    assert n - len(directed)//2 + len(faces) == 2
    for link in links:
        assert len(link) >= 3
        start = p = next(iter(link))
        while p in link:
            p = link.pop(p)
        assert p == start and not link
    code = map_code(faces, seed=None)
    assert fingerprint(code) == model['id']
    assert not CoreTopology(code).optional
    return tuple(counts)


def metric(model, stats):
    xyz = np.asarray(model['v'], dtype=float)
    assert xyz.ndim == 2 and xyz.shape[1] == 3 and np.isfinite(xyz).all()
    xyz -= xyz.mean(axis=0)
    xyz /= np.linalg.norm(xyz,axis=1).max()
    if model['g'] < 3:
        normals = list(map(tuple,model['normals']))
        assert len(set(normals)) == len(normals) == len(model['f'])
        assert set(normals) <= (BOX,DOUBLE,EXTENDED)[model['g']]
        if model['g']:
            assert set(normals) - (BOX,DOUBLE)[model['g']-1]
    for i,(ring,word) in enumerate(model['f']):
        points = xyz[ring]
        edge = points - np.roll(points,1,axis=0)
        length = np.linalg.norm(edge,axis=1)
        assert min(length) > 1e-8
        direction = edge/length[:,None]
        other = np.roll(direction,-1,axis=0)
        err = np.max(np.abs((direction*other).sum(axis=1) - np.cos(2*np.pi/np.asarray(word))))
        cross = np.cross(direction,other)
        normal = cross[0]/np.linalg.norm(cross[0])
        assert (cross @ normal).min() > 1e-8
        if model['g'] < 3:
            delta = np.linalg.norm(normal-normals[i]/np.linalg.norm(normals[i]))
            assert delta < 1e-6, (i,delta)
            stats['max_normal_error'] = max(stats['max_normal_error'],delta)
        residual = (points[0]-xyz) @ normal
        plane = np.abs(residual[ring]).max()
        residual[ring] = np.inf
        slack = residual.min()
        assert err < 1e-6 and plane < 1e-6 and slack > 1e-8, (i,err,plane,slack)
        stats['min_plane_slack'] = min(stats['min_plane_slack'],slack)
        stats['max_plane_error'] = max(stats['max_plane_error'],plane)
        stats['max_cos_error'] = max(stats['max_cos_error'],err)
        stats['faces'] += 1


def check(data):
    with LEDGER.open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['shape']=='23']
    ledger = {r['core']: r for r in rows}
    assert len(ledger) == len(data['types']) == len(rows) == sum(GROUPS)
    templates = data['templates']
    assert len(set(templates)) == len(templates) == sum(TEMPLATES)
    assert set(templates) == {r['template'] for r in rows}
    groups, inventory = Counter(), Counter()
    subsets = defaultdict(set)
    stats = dict(min_plane_slack=np.inf, max_plane_error=0., max_cos_error=0.,
                 max_normal_error=0., faces=0)
    for n,model in enumerate(data['types'],1):
        try:
            row = ledger.pop(model['id'])
            assert row['types'] == '1' and row['original_contacts'] == row['template_contacts'] == '0'
            assert row[model['pass']] == '1' and model['pass'] in list(row)[11:]
            assert 1 <= model['t'] <= len(templates)
            assert templates[model['t']-1] == row['template']
            groups[model['g']] += 1
            subsets[model['g']].add(model['t'])
            inventory[audit_map(model,row)] += 1
            metric(model,stats)
        except Exception as exc:
            raise AssertionError(f"Type {n}, map {model['id']} failed") from exc
    assert not ledger
    assert groups == dict(enumerate(GROUPS))
    assert [len(subsets[g]) for g in range(7)] == list(TEMPLATES)
    assert len(inventory) == 1386 and max(inventory.values()) == 10
    assert list(inventory.values()).count(1) == 894
    octagons = Counter()
    for counts,number in inventory.items():
        if counts[7]:
            octagons[counts[7]] += number
    assert octagons == {1:21,2:16,3:7,4:32,5:114,6:201}
    print(len(rows),'types,',len(templates),'templates,',len(inventory),'inventories')
    print('Branch counts',dict(sorted(groups.items())))
    print('Models with octagons',sum(octagons.values()))
    print('Geometric audit',stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pack', nargs='?', type=Path, default=DEFAULT)
    text = parser.parse_args().pack.read_text().strip()
    left, sep, right = text.partition('=')
    assert sep and left.strip() == 'const NoContactsData'
    check(json.loads(right.removesuffix(';')))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
