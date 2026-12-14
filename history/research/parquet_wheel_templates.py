"""Planar drawings of the wheel templates in the Parquet Atlas.

layout(code) returns positions in the unit square with y growing downward.
A position key is the first dart in that vertex's star. The second return
value gives the face index that wraps around the diagram. These are
combinatorial drawings. No metric property of a realization is assumed.

Run python3.10 research/parquet_wheel_templates.py to verify all 65 drawings
and export a preview file in tmp/wtemps.json.
"""
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from parquet_sixty_q27_core_geometry import CoreTopology


def circle(n, phase=0):
    angle = 2*np.pi*np.arange(n)/n + phase
    return np.c_[np.sin(angle), -np.cos(angle)]


def anatomy(t):
    """Read the five spoke and five rim contacts in cyclic order."""
    degree = Counter(x for sides in t.optional.values() for _, x in sides)
    hub, = (v for v, d in degree.items() if d == 5)
    todo = [hub]
    dist = {hub: 0}
    for f in todo:
        for d in t.faces[f]:
            neighbor = t.fid[t.twin[d]]
            if neighbor not in dist:
                todo.append(neighbor)
                dist[neighbor] = dist[f] + 1
    spokes = [t.vid[d] for d in t.faces[hub]]
    rim = [t.vid[t.prev[t.twin[d]]] for d in t.faces[hub]]
    assert len(set(spokes + rim)) == 10
    assert set(spokes + rim) <= set(t.optional)
    return dist, spokes, rim


def draw(t, outer, spokes, rim):
    """Start with a Tutte embedding and improve legibility of the wheel."""
    outside = [t.vid[d] for d in t.faces[outer]]
    inside = sorted(set(t.vid.values()) - set(outside))
    vertices = inside + outside
    coord = {v: i for i, v in enumerate(vertices)}
    n = len(inside)
    i = np.array([coord[t.vid[d]] for d in range(len(t.fid))])
    j = i[t.follow]
    laplacian = np.diag(np.bincount(i))
    laplacian[i, j] = -1
    boundary = circle(len(outside))[::-1]
    interior = np.linalg.solve(laplacian[:n, :n], -laplacian[:n, n:] @ boundary)

    # Align the wheel with the first spoke at the top in screen coordinates.
    z = np.vstack((interior, boundary))
    q = np.array([coord[v] for v in spokes + rim])
    goal = np.vstack([circle(5)*.26, circle(5, np.pi/5)*.48])
    a, _, b = np.linalg.svd(z[q].T @ goal)
    assert np.linalg.det(a @ b) > 0
    z = z @ (a @ b)

    # Arrays of consecutive triples along bounded faces, and edges with at
    # least one internal endpoint. A site needs clear space for a hit target.
    corners = [d for d in range(len(i)) if t.fid[d] != outer]
    r = i[corners]
    s = j[corners]
    u = j[np.array(t.follow)[corners]]
    sel = np.nonzero((i < j) & (i < n))[0]
    ii, jj = i[sel], j[sel]
    contact = np.isin(vertices, list(t.optional))
    near = contact[ii] | contact[jj]
    weights = 145*np.where(near, 1.5, 1.)
    minimum = .16 + .065*near
    owner = np.array([t.fid[d] for d in corners])
    count = np.bincount(owner, minlength=len(t.faces))
    count[outer] = 1  # Unused in the centroid computation below.
    a0 = np.where(count[owner] == 3, .112, .139)
    target = np.where(count[owner] == 3, .042, .064)

    def centroids(data):
        return np.column_stack([
            np.bincount(owner, weights=column, minlength=len(count))
            for column in data.T
        ])/count[:, None]

    def positions(x):
        theta = x[n*2:]
        rot = (z[n:]*np.cos(theta)[:, None]
               + z[n:, ::-1]*np.sin(theta)[:, None]*[-1, 1])
        return np.vstack((x[:n*2].reshape(-1, 2), rot))

    def loss(x):
        # Each outer vertex can move along the unit circle.
        theta = x[n*2:]
        X = positions(x)
        g = np.zeros_like(X)
        dc = X[q] - goal
        value = 190*(dc*dc).sum()
        g[q] += 380*dc

        delta = X[ii] - X[jj]
        length = np.sqrt((delta*delta).sum(axis=1) + 1e-14)
        short = np.minimum(0, length - minimum)
        value += np.sum(weights*short**2 + 3*(length - .32)**2)
        dg = (2*(weights*short + 3*(length - .32))/length)[:, None]*delta
        np.add.at(g, ii, dg)
        np.add.at(g, jj, -dg)

        # A log barrier on signed turns discourages nearly straight angles.
        # For very small and negative turns during the search, use a quadratic
        # extension. Check actual convexity independently after optimization.
        pq = X[s] - X[r]
        qr = X[u] - X[s]
        den = .037 + (pq*pq + qr*qr).sum(axis=1)
        scale = a0*np.sqrt(den)
        turn = (pq[:, 0]*qr[:, 1] - pq[:, 1]*qr[:, 0])/scale
        v = turn.clip(.1, 1)
        D = np.minimum(turn - .1, 0)
        value += np.sum(v - 1 - np.log(v) + D*(50*D - 9))
        k = 1 - 1/v + 100*D
        da = (k/scale)[:, None]
        dt = (k*turn/den)[:, None]
        dp = da*np.c_[-qr[:, 1], qr[:, 0]] + dt*pq
        dr = da*np.c_[-pq[:, 1], pq[:, 0]] - dt*qr
        np.add.at(g, r, dp)
        np.add.at(g, u, dr)
        np.add.at(g, s, -dp-dr)

        # Penalize skinny faces by measuring clearances of their centroids.
        ap = centroids(X[r])[owner] - X[r]
        leg = np.sqrt((pq*pq).sum(axis=1) + 1e-14)
        altitude = (pq[:, 0]*ap[:, 1] - pq[:, 1]*ap[:, 0])/leg
        dv = np.minimum(altitude - target, 0)
        value += 1400*(dv @ dv)
        ff = (2800*dv/leg)[:, None]
        dg = ff*(np.c_[ap[:, 1], -ap[:, 0]] - (altitude/leg)[:, None]*pq)
        da = ff*np.c_[-pq[:, 1], pq[:, 0]]
        np.add.at(g, s, dg)
        np.add.at(g, r, centroids(da)[owner] - dg - da)

        dt = theta - np.mean(theta)
        value += 11*(dt @ dt)
        gradient = X[n:, 0]*g[n:, 1] - X[n:, 1]*g[n:, 0] + 22*dt
        return value, np.r_[g[:n].ravel(), gradient]

    x0 = np.r_[z[:n].ravel(), np.zeros(len(outside))]
    sol = minimize(loss, x0, method='L-BFGS-B', jac=True)
    p = positions(sol.x)
    p = (p - (p.max(0) + p.min(0))/2)/np.ptp(p, axis=0).max() + .5
    positions_by_vertex = {v: tuple(map(float, xy)) for v, xy in zip(vertices, p)}
    return sol.fun, positions_by_vertex, outer


def convex(t, positions, outer, scale=1000):
    """Check all face supporting lines with integers after rounding.

    Every bounded polygon is strictly convex and oriented positively. Its
    boundary contributions cancel those from its neighbors, leaving a simple
    outer polygon of opposite winding. Thus the interiors tile it once.
    """
    p = {v: (round(x*scale), round(y*scale)) for v, (x, y) in positions.items()}
    for f, face in enumerate(t.faces):
        direction = -1 if f == outer else 1
        ring = [p[t.vid[d]] for d in face]
        for a, b in zip(ring, ring[1:] + ring[:1]):
            dx, dy = b[0] - a[0], b[1] - a[1]
            for c in ring:
                if c != a and c != b:
                    if direction*(dx*(c[1]-a[1]) - dy*(c[0]-a[0])) <= 0:
                        return False
    return len(set(p.values())) == len(p)


def layout(code):
    """Return the most legible valid drawing among large outer faces."""
    t = CoreTopology(code)
    dist, spokes, rim = anatomy(t)
    candidates = [i for i in dist if dist[i] >= 3
                  and all(t.vid[d] not in t.optional for d in t.faces[i])]
    minimum = max(4, max(len(t.faces[i]) for i in candidates) - 1)
    options = sorted((draw(t, i, spokes, rim) for i in candidates
                      if len(t.faces[i]) >= minimum), key=lambda entry: entry[0])
    for _, pos, outer in options:
        if convex(t, pos, outer) and convex(t, pos, outer, scale=10**6):
            return pos, outer
    raise ValueError('No strictly convex wheel drawing found')


def sources():
    root = Path(__file__).resolve().parents[1]/'output/parquet-atlas-remainder'
    with gzip.open(root/'templates-and-inverses.json.gz') as data:
        templates = json.load(data)['templates']
    with open(root/'ordinary-cores.csv') as rows:
        keys = dict.fromkeys(r['template'] for r in csv.DictReader(rows)
                             if r['group'] == 'Wheel')
    return {k: tuple(map(tuple, templates[k])) for k in keys}


if __name__ == '__main__':
    from itertools import combinations
    from math import dist
    drawings = {}
    clearance = 1
    for key, code in sources().items():
        positions, outer = drawings[key] = layout(code)
        t = CoreTopology(code)
        assert all(t.vid[d] not in t.optional for d in t.faces[outer])
        gaps = [dist(positions[a], positions[b])
                for a, b in combinations(t.optional, 2)]
        clearance = min(clearance, min(gaps))
    assert len(drawings) == 65 and clearance > .12
    print(f'{len(drawings)} convex wheel maps, minimum site spacing {clearance:.5f}')
    Path('tmp/wtemps.json').write_text(json.dumps(drawings))
