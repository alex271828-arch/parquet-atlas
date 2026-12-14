"""Compute numerical 3D representatives for the Parquet Atlas wheel classes.

Run python3.10 research/parquet_wheel_realizations.py from CRP. Each record
contains the canonical masks, the permutations on site indices, and XYZ for
each mask in CoreTopology.points order. Closed endpoints coincide. The origin
of dart d is t.origin[d], and its end is t.origin[t.twin[d]]. For an opened
3 corner, insert the end of the previous dart before the dart's own origin.

All masks of each ordinary core use a single set of oriented face frames.
The spectral start and nonlinear fit are heuristic. We check all edge vectors,
prescribed turns, convex folds, and strict supporting planes numerically.
The separate census and catalogue determine which masks are required.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import null_space, solve
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

from parquet_wheel_catalogue import CoreTopology, DATA, entry, load_cores


def fixed_folds(t):
    """Return cosines between outward normals at trivalent and 3535 links.

    An ordinary opening creates two 566 endpoints. We look for this same fold
    at each splittable site, even where an individual mask leaves the contact
    closed. A permanently closed 3535 site can have a different fold.
    """
    folds = {}
    for star in t.stars:
        w = [t.label[d] for d in star]
        if len(star) == 3:
            triples = [w[i:] + w[:i] for i in range(3)]
        elif star[0] in t.optional:
            assert w in ([3, 5, 3, 5], [5, 3, 5, 3])
            triples = [(5, 6, 6)] * 4
        else:
            continue
        for d, triple in zip(star, triples):
            a, b, c = -np.cos(2 * np.pi / np.array(triple))
            cos = (a * b - c) / np.sqrt((1 - a * a) * (1 - b * b))
            if d in folds:
                assert abs(cos - folds[d]) < 1e-9
            folds[d] = folds[t.twin[d]] = cos
    return folds


def local_tangents(t):
    """The total turn through a 3 corner and a pair of 6 corners is the same."""
    side = np.zeros((len(t.fid), 3))
    for face in t.faces:
        a = np.cumsum([2 * np.pi / t.label[d] for d in face])
        side[list(face), 0] = np.cos(a)
        side[list(face), 1] = np.sin(a)
    return side


def spectral_start(t, side, dual=False, perturb=False):
    """Align the planar tangents with a trial embedding via orthogonal Procrustes."""
    if dual:
        n, owner = len(t.faces), t.fid
    else:
        n = len(t.stars)
        owner = {d: i for i, s in enumerate(t.stars) for d in s}

    lap = np.zeros((n, n))
    for d, e in enumerate(t.twin):
        i, j = owner[d], owner[e]
        lap[i, i] += 1
        lap[i, j] -= 1
    if perturb:
        lap += 0.1 * np.diag(np.random.default_rng(42).normal(size=n))
    x = np.linalg.eigh(lap)[1][:, 1:4]
    x = x / np.linalg.norm(x, axis=1)[:, None]
    if dual:
        tang = np.array([np.cross(x[owner[d]], x[owner[e]]) for d, e in enumerate(t.twin)])
    else:
        tang = np.array([x[owner[e]] - x[owner[d]] for d, e in enumerate(t.twin)])
    tang /= np.linalg.norm(tang, axis=1)[:, None]
    mats = np.array([tang[list(f)].T @ side[list(f)] for f in t.faces])
    u, _, v = np.linalg.svd(mats)
    u[:, :, 2] *= np.linalg.det(u @ v)[:, None]
    frame = u @ v
    if np.mean([frame[i, :, 2] @ x[owner[f[0]]] for i, f in enumerate(t.faces)]) < 0:
        frame[:, :, :2] *= -1
    return frame


def skew(x):
    return np.cross(x[:, None, :], np.eye(3)[None, :, :]).transpose((0, 2, 1))


def fit(t, side, frame):
    """Damped Gauss-Newton iteration using incremental rotations of the frames."""
    n = len(t.faces)
    folds = fixed_folds(t)
    face = np.array([t.fid[d] for d in range(len(t.twin))])
    d = np.array([i for i, e in enumerate(t.twin) if i < e])
    e = np.array(t.twin)[d]
    di, ei = face[d], face[e]
    known = np.array(sorted(set(d) & set(folds)), dtype=int)
    fi, fj = face[known], face[np.array(t.twin)[known]]
    cos = np.array([folds[i] for i in known])

    def error(a, full=False):
        tang = (a[face] @ side[:, :, None])[:, :, 0]
        normal = a[:, :, 2]
        ray = tang[d] + tang[e]
        angle = (normal[fi] * normal[fj]).sum(axis=1) - cos
        residual = np.r_[ray.ravel(), angle]
        if not full:
            return residual @ residual
        jac = np.zeros((len(residual), 3 * n))
        idx = np.arange(len(d) * 3)
        for ids, darts in ((di, d), (ei, e)):
            cols = (3 * np.repeat(ids, 3))[:, None] + np.arange(3)
            jac[idx[:, None], cols] = -skew(tang[darts]).reshape(-1, 3)
        cross = np.cross(normal[fi], normal[fj])
        for ids, sign in ((fi, 1), (fj, -1)):
            cols = (3 * ids)[:, None] + np.arange(3)
            jac[(len(idx) + np.arange(len(fi)))[:, None], cols] = sign * cross
        return residual, jac, tang

    alpha = 1e-3
    for _ in range(80):
        residual, jac, tang = error(frame, True)
        value = residual @ residual
        if value < 1e-22:
            break
        h, rhs = jac.T @ jac, -jac.T @ residual
        for trial in range(10):
            inc = solve(h + np.eye(len(rhs)) * alpha, rhs, assume_a='pos')
            proposed = Rotation.from_rotvec(inc.reshape(-1, 3)).as_matrix() @ frame
            if error(proposed) < value:
                frame = proposed
                alpha = max(alpha / 4, 1e-11)
                break
            alpha *= 3
        else:
            return None
    else:
        return None

    normal = frame[:, :, 2]
    convex = (np.cross(normal[di], normal[ei]) * tang[d]).sum(axis=1)
    if convex.max() < -1e-4:
        # The antipodal embedding has opposite boundary orientation.
        frame[:, :, :2] *= -1
    elif convex.min() < 1e-4:
        return None
    return frame


def frames(t):
    side = local_tangents(t)
    for dual, perturb in ((False, True), (False, False), (True, False), (True, True)):
        frame = fit(t, side, spectral_start(t, side, dual, perturb))
        if frame is not None:
            assert np.max(np.abs(frame.transpose(0, 2, 1) @ frame - np.eye(3))) < 1e-9
            assert np.min(np.linalg.det(frame)) > 0
            return frame
    raise ArithmeticError('Unable to find consistent convex frames')


def length_space(t, frame):
    """Build planar closure equations and the oriented incidence matrix.

    Each old edge has one length shared by the two incident faces. Each
    optional edge has one more length and lies along the unit bisector of
    the old incoming and outgoing directions at the acute corners.
    """
    side = local_tangents(t)
    face = np.array([t.fid[d] for d in range(len(t.twin))])
    tang = (frame[face] @ side[:, :, None])[:, :, 0]
    old = [d for d, e in enumerate(t.twin) if d < e]
    index = {p: i for i, p in enumerate(t.points)}
    source = {d: index[t.origin[d]] for d in t.fid}
    target = {d: index[t.origin[e]] for d, e in enumerate(t.twin)}
    incidence, rays = [], []
    rows = np.zeros((len(t.faces), 2, len(old) + len(t.optional)))
    for d, e in enumerate(t.twin):
        rows[t.fid[d], :, old.index(min(d, e))] = side[d, :2]
        assert np.linalg.norm(tang[d] + tang[e]) < 1e-9
    for d in old:
        incidence.append((source[d], target[d]))
        rays.append(tang[d])
    for i, v in enumerate(t.optional):
        a, b = [d for d in t.fid if t.vid[d] == v and t.label[d] == 3]
        for d in (a, b):
            rows[t.fid[d], :, len(old) + i] = side[d, :2] + side[t.prev[d], :2]
        assert np.linalg.norm(tang[a] + tang[t.prev[a]] + tang[b] + tang[t.prev[b]]) < 1e-9
        rays.append(tang[a] + tang[t.prev[a]])
        incidence.append((target[t.prev[a]], source[a]))
    rays = np.array(rays)
    assert np.max(np.abs(np.linalg.norm(rays, axis=1) - 1)) < 1e-9
    closure = rows.reshape((-1, rows.shape[-1]))
    basis = null_space(closure, rcond=1e-8)
    boundary = np.zeros((len(incidence), len(t.points)))
    for i, (p, q) in enumerate(incidence):
        boundary[i, p] = -1
        boundary[i, q] = 1
    return basis, boundary, rays


def coordinates(t, frame, masks):
    """Choose a balanced positive metric by minimizing squared edge lengths.

    The lower bounds set a drawing scale. They do not limit existence,
    since any feasible strictly positive metric can be scaled to meet them.
    """
    basis, boundary, rays = length_space(t, frame)
    old, n = len(basis) - len(t.optional), len(t.optional)
    lengths = []
    for mask in masks:
        active = np.array([True] * old + [bool(mask >> i & 1) for i in range(n)])
        subspace = basis @ null_space(basis[~active], rcond=1e-9)
        mat = subspace[active]
        goal = np.array([1.] * old + [.62] * mask.bit_count())
        x = mat.T @ goal
        if np.min(mat @ x - goal) < -1e-7:
            result = minimize(lambda z: .5 * z @ z, x, jac=lambda z: z, method='SLSQP',
                              constraints=[{'type': 'ineq', 'fun': lambda z: mat @ z - goal,
                                            'jac': lambda z: mat}],
                              tol=1e-9, options={'maxiter': 500})
            x = result.x
            assert np.min(mat @ x - goal) > -1e-6, (mask, result.message)
        lengths.append(subspace @ x)
        assert np.max(np.abs(lengths[-1][~active]), initial=0.) < 1e-8
    lengths = np.array(lengths)
    xyz = np.einsum('ve,ej,me->mvj', np.linalg.pinv(boundary), rays, lengths, optimize=True)
    for j, (p, q) in enumerate(t.optional.values()):
        a, b = t.points.index(p), t.points.index(q)
        zero = ((np.array(masks) >> j) & 1) == 0
        assert np.max(np.linalg.norm(xyz[zero, a] - xyz[zero, b], axis=1), initial=0.) < 1e-8
        xyz[zero, a] = xyz[zero, b]
    xyz = np.round(xyz, 10)
    assert np.max(np.abs(boundary @ xyz - lengths[:, :, None] * rays)) < 1e-8
    return xyz


def audit(t, frame, xyz, masks):
    """Every vertex belongs to exactly its prescribed supporting planes."""
    face_vertex = np.zeros((len(t.faces), len(t.points)), dtype=bool)
    for d in t.fid:
        face_vertex[t.fid[d], t.points.index(t.origin[d])] = True
        face_vertex[t.fid[d], t.points.index(t.origin[t.twin[d]])] = True
    projection = xyz @ frame[:, :, 2].T
    heights = projection[:, [t.points.index(t.origin[f[0]]) for f in t.faces], range(len(t.faces))]
    delta = heights[:, :, None] - projection.transpose((0, 2, 1))
    on = np.broadcast_to(face_vertex, delta.shape).copy()
    for j, (p, q) in enumerate(t.optional.values()):
        a, b = t.points.index(p), t.points.index(q)
        zero = ((np.array(masks) >> j) & 1) == 0
        on[zero, :, a] |= on[zero, :, b]
        on[zero, :, b] |= on[zero, :, a]
    slack, error = np.min(delta[~on]), np.max(np.abs(delta[on]))
    assert slack > 1e-7 and error < 1e-8, (slack, error)
    return slack, error


def export(path):
    result = {}
    count, min_slack, max_residual = 0, np.inf, 0.
    for row, code in load_cores():
        uid = row['core']
        t, rec = CoreTopology(code), entry(code)
        masks = rec['masks']
        assert list(t.optional) == rec['sites']
        assert len(masks) == int(row['types'])
        frame = frames(t)
        xyz = coordinates(t, frame, masks)
        slack, residual = audit(t, frame, xyz, masks)
        min_slack = min(slack, min_slack)
        max_residual = max(residual, max_residual)
        result[uid] = dict(masks=masks, perms=rec['group'], xyz=xyz.tolist())
        count += len(masks)
    assert len(result) == 532 and count == 34324
    print('Cores', len(result), 'types', count, 'minimum slack', min_slack,
          'maximum plane residual', max_residual)
    path.write_text(json.dumps(result, separators=(',', ':')))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, default=DATA.parent / 'tmp/wreal.json')
    export(cli.parse_args().out)
