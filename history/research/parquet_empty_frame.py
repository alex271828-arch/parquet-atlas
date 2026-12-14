"""Build the 1,423 cubic frame models in No pentagon contacts.

Run python3.10 research/parquet_empty_frame.py in CRP.
The directions are the certified integer normals in the original coordinate
frame. We first verify each original integer witness. For the viewer we use
the unique lengths minimizing sum(ell**2/2 - log(ell)) with these directions
and all faces closed. This avoids arbitrary long thin faces in LP witnesses.
The origin is the vertex centroid and the RMS edge length is 1.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.linalg import null_space

from parquet_pass_b_saturated_parents import CoreTopology, unsaturate, remove_caps, fingerprint
import parquet_pass_b_empty_box_corners as box
import parquet_pass_b_small_frames as ref

FAMILIES = ('Box with diagonal cuts', 'Two reflected cubic frames',
            'Reflected frames plus equatorial planes')
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'output' / 'parquet-atlas-remainder'


def packed(path):
    with gzip.open(path, 'rt') as f:
        return json.load(f)


def certified_frames():
    register = packed(DATA / 'templates-and-inverses.json.gz')
    witnesses = {uid: [0, ns, hs] for uid, (ns, hs) in packed(box.CERTIFICATE).items()}
    for uid, (ns, hs) in packed(ref.WITNESSES).items():
        assert uid not in witnesses
        witnesses[uid] = [1 if max(ns) < ref.SMALL else 2, ns, hs]
    for uid, record in register['later_support_witnesses'].items():
        assert uid not in witnesses
        witnesses[uid] = record
    with (DATA / 'ordinary-cores.csv').open() as f:
        for r in csv.DictReader(f):
            if r['shape'] != '23' or r['empty_subgroup'] not in FAMILIES:
                continue
            uid = r['core']
            tid, steps = register['from_template_to_core'][uid]
            c = tuple(map(tuple, register['templates'][tid]))
            assert fingerprint(c) == tid == r['template']
            for step in steps:
                c = unsaturate(c, step['open_pairs'])
                if step['remove_cap_faces']:
                    c, _ = remove_caps(CoreTopology(c), step['remove_cap_faces'])
            assert fingerprint(c) == uid
            t = CoreTopology(c)
            level, ns, hs = witnesses.pop(uid)
            assert FAMILIES[level] == r['empty_subgroup'] and not t.optional
            module = ref if level else box
            dictionary = [box.NORMALS, ref.DIRECTIONS[:ref.SMALL], ref.DIRECTIONS][level]
            normals = [dictionary[i] for i in ns]
            assert len(set(ns)) == len(hs) == len(t.faces) == len(ns)
            assert all(module.turn(ns[a], ns[b], ns[c]) == k
                       for a, b, c, k in box.obligations(t))
            box.verify_supports(t, normals, hs)
            yield level, uid, t, normals, hs
    assert not witnesses


def choose_lengths(closure, initial):
    # Columns of Q are feasible length variations. The initial lengths are
    # feasible by the integer certificate. Project away roundoff drift.
    Q = null_space(closure, rcond=1e-11)
    x = Q @ (Q.T @ initial)
    x /= np.sqrt(np.mean(x*x))
    assert x.min() > 0
    def objective(ell):
        return 0.5*(ell @ ell) - np.log(ell).sum()
    for _ in range(80):
        grad = Q.T @ (x - 1/x)
        if np.linalg.norm(grad) <= 2e-10:
            break
        Hess = Q.T @ ((1 + 1/x**2)[:, None]*Q)
        direction = -Q @ np.linalg.solve(Hess, grad)
        step = min(1., 0.99 / max(.01, (-direction/x).max()))
        old = objective(x)
        change = (x - 1/x) @ direction
        while objective(x+step*direction) > old + step*change/4 + 1e-14:
            step /= 2
            assert step > 1e-12
        x += step*direction
    assert np.linalg.norm(Q.T @ (x - 1/x)) < 1e-8 and min(x) > 1e-4
    assert abs(np.mean(x*x)-1) < 1e-8 and np.linalg.norm(closure@x) < 1e-10
    return x


def realize(t, normals, hs):
    N, h = np.asarray(normals, dtype=float), np.asarray(hs, dtype=float)
    vertex = {d: i for i, s in enumerate(t.stars) for d in s}
    first = []
    for s in t.stars:
        incident = [t.fid[d] for d in s]
        first.append(np.linalg.lstsq(N[incident], h[incident], rcond=None)[0])
    first = np.array(first)
    edges = [d for d, e in enumerate(t.twin) if d < e]
    u = [vertex[d] for d in edges]
    v = [vertex[t.twin[d]] for d in edges]
    a = [t.fid[d] for d in edges]
    b = [t.fid[t.twin[d]] for d in edges]
    D = np.cross(N[a], N[b])
    D /= np.linalg.norm(D, axis=1)[:, None]
    initial = ((first[v]-first[u])*D).sum(axis=1)
    assert min(initial) > 0
    idx = np.arange(len(edges))
    matrix = np.zeros((len(t.faces),3,len(edges)))
    matrix[a, :, idx] = D
    matrix[b, :, idx] = -D
    ell = choose_lengths(matrix.reshape((-1, len(edges))), initial)
    incidence = np.zeros((len(edges), len(first)))
    incidence[idx, u] = -1
    incidence[idx, v] = 1
    xyz = np.linalg.lstsq(incidence, ell[:, None]*D, rcond=1e-11)[0]
    assert np.max(np.abs(xyz[v]-xyz[u]-ell[:, None]*D)) < 1e-9
    return dict(v=xyz.tolist(), normals=normals,
                f=[[[vertex[d] for d in ring], [t.label[d] for d in ring]]
                   for ring in t.faces])


def audit(m):
    P = np.array(m['v'])
    N = np.array(m['normals'], dtype=float)
    N /= np.linalg.norm(N, axis=1)[:, None]
    assert np.max(np.abs(P.mean(axis=0))) < 1e-9
    on_face = np.zeros((len(P), len(N)), bool)
    I, J, K, W, F = [], [], [], [], []
    for i,(ring,word) in enumerate(m['f']):
        on_face[ring,i] = True
        I.extend(ring[-1:]+ring[:-1])
        J.extend(ring)
        K.extend(ring[1:]+ring[:1])
        W.extend(word)
        F.extend([i]*len(word))
    H = P @ N.T
    slack = H.max(axis=0) - H
    u, v = P[J]-P[I], P[K]-P[J]
    lengths = np.linalg.norm(v, axis=1)
    un = u / np.linalg.norm(u, axis=1)[:,None]
    vn = v / lengths[:,None]
    angle_err = np.max(np.abs((un*vn).sum(axis=1)-np.cos(2*np.pi/np.array(W))))
    assert np.min((np.cross(un, vn)*N[F]).sum(axis=1)) > .5
    err = max(angle_err, slack[on_face].max())
    assert err < 1e-9 and slack[~on_face].min() > 1e-6
    return err, slack[~on_face].min(), lengths.min(), lengths.max()


def run(out):
    result, counts, stats = {}, Counter(), []
    for level, uid, topo, normals, hs in certified_frames():
        m = realize(topo, normals, hs)
        stats.append(audit(m))
        counts[level] += 1
        result[uid] = m
        if len(result)%250 == 0:
            print('Verified', len(result), flush=True)
    assert len(result) == 1423 and counts == {0:693, 1:694, 2:36}
    err, gap, shortest, longest = zip(*stats)
    print('Counts', counts, 'max error', max(err), 'minimum slack', min(gap),
          'edge length interval', min(shortest), max(longest))
    out.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, default=ROOT / 'tmp' / 'empty-frame.json')
    run(cli.parse_args().out)
