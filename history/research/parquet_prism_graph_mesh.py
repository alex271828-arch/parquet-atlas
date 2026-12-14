"""Realizations for the prism and antiprism contact templates in the Parquet Atlas.

Run python3.10 research/parquet_prism_graph_mesh.py from the CRP directory.
All 15 final maps have one type per core. The graph refers to the completed
template. Reverse the recorded completion before solving the metric.
Construct each model a second way as a capped prism, capped antiprism or
swept capped antiprism. Match both sets of models and keep vertex IDs fixed.
"""
from collections import Counter
import csv
import gzip
import json
from itertools import product

import networkx as nx
import numpy as np
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist

from parquet_empty_nonframe import make_model, verify
from parquet_pass_b_saturated_parents import remove_caps, unsaturate
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import DATA, fingerprint
from parquet_wheel_catalogue import CoreTopology


SOURCE = DATA / 'parquet-atlas-remainder'
COUNTS = {20: 10, 21: 2, 22: 3}


def selected(name):
    with (SOURCE / name).open() as stream:
        return [r for r in csv.DictReader(stream) if int(r['shape']) in COUNTS]


def load_cores():
    cases = selected('later-cases.csv')
    rows = selected('ordinary-cores.csv')
    assert Counter(int(r['shape']) for r in rows) == COUNTS
    assert len(cases) == len(rows) == len({r['core'] for r in rows})
    assert len({r['template'] for r in rows}) == len(COUNTS)
    assert all(r['types'] == '1' and r['original_contacts'] == '0' for r in rows)
    assert all(r['uid'] == r['core'] and r['opened_sites'] == '0' for r in cases)
    assert {(r['uid'], r['shape'], r['template']) for r in cases} == {
        (r['core'], r['shape'], r['template']) for r in rows}
    with gzip.open(SOURCE / 'templates-and-inverses.json.gz', 'rt') as stream:
        archive = json.load(stream)
    for row in cases:
        uid = row['uid']
        tid, steps = archive['from_template_to_core'][uid]
        code = tuple(map(tuple, archive['templates'][tid]))
        assert tid == row['template'] == fingerprint(code)
        for step in steps:
            code = unsaturate(code, step['open_pairs'])
            if step['remove_cap_faces']:
                code, _ = remove_caps(CoreTopology(code), step['remove_cap_faces'])
        assert fingerprint(code) == uid
        yield uid, code


def check(mesh, code):
    """Verify the outgoing arrays, including winding and the full labelled dart map."""
    vertices, rings, angles = (mesh[k] for k in ('vertices', 'faces', 'angles'))
    faces = list(zip(rings, angles, strict=True))
    assert map_code(faces, None) == code
    edges = Counter((i, j) for ring in rings for i, j in zip(ring, ring[1:] + ring[:1]))
    assert all(count == 1 and edges[j, i] == 1 for (i, j), count in edges.items())
    assert {i for i, j in edges} == set(range(len(vertices)))
    assert len(vertices) - len(edges)//2 + len(rings) == 2
    assert len({tuple(p) for p in vertices}) == len(vertices)
    xyz = np.asarray(vertices)
    if all(len(r) == 3 for r in rings):
        assert max(abs(np.linalg.norm(xyz[i] - xyz[j]) - 1) for i, j in edges) < 1e-8
    # Positive signed slack at every off-face vertex confirms outward orientation.
    return verify(dict(v=vertices, f=faces))


def export(path):
    models = {}
    min_slack, max_plane, max_angle = np.inf, 0., 0.
    for uid, code in load_cores():
        topology = CoreTopology(code)
        assert not topology.optional
        model = make_model(topology)
        faces, words = zip(*model['f'])
        mesh = dict(vertices=model['v'], faces=faces, angles=words)
        slack, plane, angle = check(mesh, code)
        min_slack, max_plane = min(min_slack, slack), max(max_plane, plane)
        max_angle = max(max_angle, angle)
        models[uid] = mesh
    assert len(models) == sum(COUNTS.values())
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(json.dumps(models, allow_nan=False, separators=(',', ':')))
    print(len(models), 'models, minimum slack', min_slack,
          'maximum plane residual', max_plane, 'maximum angle cosine error', max_angle)


def prism(b, h, partial):
    """Three capped prism walls. A partial cap has a rectangular end."""
    a = np.arange(3) * 2*np.pi/3 + np.pi
    corners = b/np.sqrt(3)*np.stack((np.cos(a), np.sin(a), np.zeros_like(a)), axis=1)
    z = np.array((0., 0., 1.))
    vertices = [*corners, *(corners+h*z)]
    for i, x in enumerate(corners):
        t = (corners[(i+1)%3]-x)/b
        n = np.cross(t, z)
        d = 1 if i < partial else min(b, h)
        for p, q in product(sorted({d/2, b-d/2}), sorted({d/2, h-d/2})):
            vertices.append(x + p*t + q*z + n*d/np.sqrt(2))
    return np.stack(vertices)


def square(cuts, extended):
    """A square antiprism capped with two square pyramids, optionally cut and extended."""
    a = np.arange(8)*np.pi/4
    radius = 1/np.sqrt(2)
    h = 2**-.25
    side = 1 + int(cuts > 0)
    v = side*np.stack((radius*np.cos(a), radius*np.sin(a), h*np.mod(np.arange(8), 2)), axis=1)
    vertices = [*v]
    for i in (0, 1):
        apex = side*np.array([0, 0, (h+radius if i else -radius)])
        if 1-i < cuts:
            vertices.extend((v[i::2]+apex)/2)
        else:
            vertices.append(apex)
    points = np.stack(vertices)
    if extended:
        points = np.concatenate((points, points+(v[3]-v[1])/side))
    return points


def construct(vertices):
    """Recover the canonical angle code directly from the supporting planes."""
    hull = ConvexHull(vertices)
    x = vertices[hull.vertices]
    x -= x.mean(axis=0)
    labels = {}
    for n in hull.equations[:, :3]:
        r = x@n
        f = np.flatnonzero(r.max()-r < 1e-7)
        face = tuple(sorted(f))
        if face in labels:
            continue
        p = x[f]-x[f].mean(axis=0)
        f = f[np.argsort(np.arctan2(p@np.cross(n, p[0]), p@p[0]))]
        theta = np.roll(x[f], -1, axis=0)-x[f]
        u = theta/np.linalg.norm(theta, axis=1)[:, None]
        k = np.rint(2*np.pi/np.arccos(np.sum(u*np.roll(u, 1, axis=0), axis=1))).astype(int)
        labels[face] = (f.tolist(), k.tolist())
    uid = fingerprint(map_code(list(labels.values()), None))
    return uid, x


def match(pts, vertices):
    """Order the explicit construction as in the independent numerical model."""
    def graph(x):
        d = cdist(x, x)
        g = nx.Graph()
        for i, a in enumerate(d):
            g.add_node(i, lab=tuple(sorted(np.round(a, 6))))
        for i in range(len(d)):
            for j in range(i):
                g.add_edge(i, j, d=round(d[i, j], 6))
        return g
    iso = nx.algorithms.isomorphism.GraphMatcher(
        graph(vertices), graph(pts), node_match=lambda a, b: a == b, edge_match=lambda a, b: a == b)
    for m in iso.isomorphisms_iter():
        q = pts[[m[i] for i in range(len(vertices))]]
        if np.linalg.det(q.T@vertices) > 1.e-5:
            assert np.max(np.abs(cdist(q, q) - cdist(vertices, vertices))) < 1e-8
            return q
    raise ValueError('No oriented congruence')


def explicit_models():
    """Three kinds of full cap are distinct unless all three walls are flat-ended."""
    for r in range(4):
        d = 1 + (r > 0)
        dimensions = [(d, d)] if r == 3 else [(d, d), (d+1, d), (d, d+1)]
        for b, h in dimensions:
            yield 20, (b, h, r), prism(b, h, r)
    for c in range(3):
        yield 22, (c,), square(c, False)
        if c < 2:
            yield 21, (c,), square(c, True)


def constructive(source, path):
    meshes = json.loads(source.read_text())
    codes = dict(load_cores())
    shapes = {r['uid']: int(r['shape']) for r in selected('later-cases.csv')}
    models = {}
    for shape, parameters, v in explicit_models():
        uid, x = construct(v)
        assert shape == shapes[uid]
        model = meshes.pop(uid)
        flat_faces = parameters[-1] + (2 if shape == 21 else 0)
        assert model['angles'].count([4]*4) == flat_faces
        q = match(x, np.array(model['vertices']))
        model.update(vertices=q.tolist(), viewDirection=[1., -2., 1.25])
        print(shape, parameters, uid[:6], check(model, codes[uid]))
        models[uid] = model
    assert not meshes
    path.write_text(json.dumps(models, allow_nan=False, separators=(',', ':')))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    source = DATA.parent / 'tmp/prism-graph-mesh.json'
    export(source)
    constructive(source, source.with_name('prism-graph-constructive.json'))
