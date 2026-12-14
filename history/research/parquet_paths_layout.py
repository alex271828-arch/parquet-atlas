"""Draw path-family fivefold completions in the unit square, y down.

Run python3.10 research/parquet_paths_layout.py from CRP after exporting
tmp/paths-forms.json. Coordinates represent incidences, not edge lengths.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


def valid(rings, xy, outer):
    """Check each supporting line using the actual six-decimal coordinates.

    Each bounded face must be strictly convex, with the same winding. The
    boundary terms for interior edges cancel in pairs, leaving the opposite
    winding along the simple outer polygon. Thus each point inside the outer
    polygon is covered exactly once (away from the edges).
    """
    pts = [tuple(round(x * 10**6) for x in p) for p in xy]
    if len(set(pts)) != len(pts) or any(x < 0 or x > 10**6 for p in pts for x in p):
        return False
    signs = set()
    for i, row in enumerate(rings):
        sign = -1 if i == outer else 1
        for a, b in zip(row, row[1:] + row[:1]):
            x, y = pts[a]
            dx, dy = pts[b][0] - x, pts[b][1] - y
            for c in row:
                if c != a and c != b:
                    det = sign * (dx * (pts[c][1] - y) - dy * (pts[c][0] - x))
                    if not det:
                        return False
                    signs.add(det > 0)
    return len(signs) == 1


def prepare(f):
    rings = [v for v, w in f['faces']]
    n = max(max(v) for v in rings) + 1
    eye = np.eye(n)
    center = np.array([eye[v].mean(0) for v in rings])
    lap = np.zeros((n, n))
    for vs in rings:
        for a, b in zip(vs, vs[1:] + vs[:1]):
            lap[a, a] += 1
            lap[a, b] -= 1
    endpoint = center[f['nodes']][np.array(f['edges'])]
    mids = endpoint.mean(1) - eye[f['points']]
    return rings, center, lap, mids


def embedding(vertices, lap):
    # Start with Tutte's convex embedding. Draw squares axis-aligned.
    m = len(vertices)
    angles = (1.5 - 2 * np.arange(m)) * np.pi / m
    boundary = np.c_[np.cos(angles), np.sin(angles)]
    if m == 4:
        boundary = np.array([[1, 1], [1, -1], [-1, -1], [-1, 1]])
    else:
        boundary *= np.sqrt(np.pi / (m * .5 * np.sin(2*np.pi/m)))
    a = lap.copy()
    a[vertices] = np.eye(len(lap))[vertices]
    b = np.zeros((len(lap), 2))
    b[vertices] = boundary
    return np.linalg.solve(a, b)


def draw(f, data, outer, z):
    rings, center, lap, mids = data
    free = sorted(set(range(len(z))) - set(rings[outer]))
    eyes = np.eye(len(z))
    # Each bounded edge has two kinds of signed distances to consider.
    # 1. The face center must have enough clearance for labels.
    # 2. The next corner must lie strictly on the interior side of the edge.
    triples = [(i, v[j-1], v[j], v[(j+1) % len(v)])
               for i, v in enumerate(rings) if i != outer for j in range(len(v))]
    fid, a, b, c = np.array(triples).T
    size = np.array(list(map(len, rings)))[fid]
    named = np.isin(fid, f['nodes'])
    near = np.isin(a, f['points']) | np.isin(b, f['points'])
    u = eyes[b] - eyes[a]
    v = center[fid] - eyes[a]
    w = eyes[c] - eyes[b]
    normal = np.where(named, .221, np.where(size == 3, .066, .102))
    target = np.where(near, .238, .152)
    marked = eyes[np.array([rings[i] for i in f['nodes']])]
    offset = marked - marked.mean(axis=1, keepdims=True)
    # Preserve the five-point outline of the labelled pentagons.
    shape = ((np.roll(offset,1,axis=1) + np.roll(offset,-1,axis=1)) / 2
             - np.cos(2*np.pi/5) * offset).reshape(-1, len(z))
    q = 240 * mids.T @ mids + 28 * shape.T @ shape
    Z = z.copy()

    def loss(x):
        Z[free] = x.reshape(-1, 2)
        grad = 2 * q @ Z
        val = np.sum(grad * Z) / 2
        leg = u @ Z
        length = np.sqrt(np.sum(leg*leg, axis=1) + 1.e-15)
        short = np.minimum(length - target, 0)
        val += 135 * (short @ short) + 1.5 * np.sum((length - .33)**2)
        grad_leg = ((270*short + 3*(length - .33)) / length)[:, None] * leg
        tangent = leg / length[:, None]
        perp = tangent[:, ::-1] * [-1, 1]
        for mat, desired, weight in ((v, normal, 17.), (w, .152, 1.0)):
            diff = mat @ Z
            height = np.sum(perp * diff, axis=1)
            # One-sided logarithmic barrier, quadratically continued at 1/8
            # to let the optimizer recover from an infeasible trial.
            ratio = height / desired
            r = ratio.clip(.125, 1)
            d = np.minimum(ratio - .125, 0)
            val += weight * np.sum(r - 1 - np.log(r) + d*(32*d - 7))
            k = weight * (1 - 1/r + 64*d) / desired
            dg = k[:, None] * perp
            grad += mat.T @ dg
            grad_leg -= dg * (np.sum(tangent*diff, axis=1) / length)[:, None]
        grad += u.T @ grad_leg
        return val, grad[free].ravel()

    result = minimize(loss, z[free].ravel(), method='L-BFGS-B', jac=True,
                      options=dict(maxiter=190, ftol=2.e-9))
    Z[free] = result.x.reshape(-1, 2)
    return result.fun, Z


def first_end(f):
    k = 1
    while k < len(f['edges']) and f['edges'][k][0] == k:
        k += 1
    return k


def orient(f, center, X, m):
    """Read the first chain from left to right, the second below it."""
    points = center[f['nodes']] @ X
    k = first_end(f)
    dx, dy = points[k] - points[0]
    angle = np.arctan2(dy, dx)
    if m == 4:
        angle = np.rint(angle * 2 / np.pi) * np.pi / 2
    sn, cs = np.sin(angle), np.cos(angle)
    X = X @ np.array([[cs, -sn], [sn, cs]])
    if len(f['edges']) > k:
        y = center[f['nodes']] @ X[:, 1]
        if y[k+1:len(f['edges'])+2].mean() < y[:k+1].mean():
            X[:, 1] *= -1
    return ((X - (X.max(0) + X.min(0))/2) / np.ptp(X, axis=0).max() + .5).round(6)


def layout(f):
    data = prepare(f)
    rings, center, lap, mids = data
    options = []
    # Leave every pentagon and every contact in the interior.
    for i, (v, w) in enumerate(f['faces']):
        if i in f['nodes'] or 5 in w or set(v) & set(f['points']) or len(v) < 4:
            continue
        z = embedding(v, lap)
        r = np.linalg.norm((center[f['nodes']] @ z), axis=1)
        cost = float(r.max() + .4*r.mean() + .24*(len(set(w)) > 1)
                     - .33*len(v))
        options.append((cost, i, z))
    best = None
    for cost, i, z in sorted(options):
        value, X = draw(f, data, i, z)
        xy = orient(f, center, X, len(rings[i]))
        word = f['faces'][i][1]
        pts = center[f['nodes']] @ xy
        spread = np.linalg.norm(pts - .5, axis=1)
        # Prefer to keep pentagons inside, fairly circular and not too eccentric.
        radius = np.linalg.norm((xy[np.array([rings[g] for g in f['nodes']])] - pts[:, None, :]), axis=2)
        value += 26 * (np.std(radius,1).sum() + spread.max())
        value += 12 * (len(set(word)) > 1)
        value += 48 * np.linalg.norm(mids @ xy, axis=1).max()
        value += .8 * cost
        # Let the path use the width of the drawing.
        value -= 10 * (pts[first_end(f), 0] - pts[0, 0])
        xy = xy.tolist()
        if (not best or value < best[0]) and valid(rings, xy, i):
            best = value, dict(xy=xy, outer=i)
    if best is None:
        raise ValueError(f['id'])
    return best[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--forms', type=Path, default=Path('tmp/paths-forms.json'))
    parser.add_argument('--out', type=Path, default=Path('tmp/paths-layout.json'))
    parser.add_argument('--jobs', type=int, default=4)
    args = parser.parse_args()
    forms = json.loads(args.forms.read_text())
    with ProcessPoolExecutor(args.jobs) as pool:
        result = {f['id']: entry for f, entry in zip(forms, pool.map(layout, forms))}
    assert len(result) == len(forms) == 332
    args.out.write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print(f'Wrote {len(result)} strictly convex drawings to {args.out}')


if __name__ == '__main__':
    main()
