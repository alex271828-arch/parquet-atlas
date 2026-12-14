"""Planar maps of the twelve completed cycle, prism and antiprism templates.

Run python3.10 research/parquet_cycles_layout.py in CRP after exporting
tmp/cycles-index.json. Vertices follow CoreTopology.stars order, with y down
in a unit square. Distances have no metric significance in these drawings.
"""
import json
from pathlib import Path

import numpy as np

from parquet_paths_layout import prepare, embedding, draw, valid

TMP = Path(__file__).resolve().parents[1] / 'tmp'
# Choose an octagon or an inert outer rectangle where possible. The prism
# and antiprism use Q as the outer face. No contact lies on any boundary.
OUTER = (15, 17, 16, 7, 5, 15, 23, 3, 31, 22, 21, 25)
# Positive 45-degree steps in SVG coordinates. A generally appears at or
# near the top, and the triangle ABC is above DEF in both prism layouts.
TURN = (2, -2, 0, 0, 0, 2, 1, -1, 0, 0, 2, 4)


def orient(z, vertices, number):
    # Rotate to make an outer edge horizontal. Favor a horizontal upper side.
    d = z[vertices[1]] - z[vertices[0]]
    a = np.arctan2(d[1], d[0]) + np.pi - TURN[number-1]*np.pi/4
    c, s = np.cos(a), np.sin(a)
    z = z @ np.array([[c, -s], [s, c]])
    if number == 5:
        z[:, 0] *= -1
    if number == 9:
        z = z[:, ::-1]
    return ((z - .5 * (z.max(0) + z.min(0))) / np.ptp(z, axis=0).max() + .5).round(6)


def margins(f, data, xy, outer):
    rings, center, _, _ = data
    pts = np.round(600*xy, 2)
    if not valid(rings, pts/600, outer):
        return None
    labels = (center @ pts).round(2)

    def clearance(which):
        best = 600
        for i in which:
            if i == outer:
                continue
            p = pts[rings[i]]
            edges = np.roll(p, -1, axis=0)-p
            normals = edges[:, ::-1]*[-1, 1]
            h = np.abs(np.sum((labels[i] - p) * normals, axis=1))
            best = min(best, np.min(h / np.linalg.norm(normals, axis=1)))
        return best

    sites = pts[f['points']]
    ids = [n for n in f['nodes'] + f['rects'] if n != outer]
    reach = np.linalg.norm(sites[:, None] - labels[ids], axis=2).min()
    distances = np.linalg.norm(sites[:, None] - sites, axis=2)
    sep = distances[np.triu_indices(len(sites), 1)].min()
    return np.array([clearance(f['nodes']), clearance(f['rects']), reach, sep])


def layout(f):
    n = f['number']
    outer = OUTER[n-1]
    rects = [i for i, (_, w) in enumerate(f['faces']) if w == [4]*4]
    f = dict(f, rects=rects)
    data = prepare(f)
    rings, _, lap, _ = data
    boundary = rings[outer]
    assert not set(boundary) & set(f['points'])
    assert outer not in f['nodes']
    assert [j for j, r in enumerate(f['sites']) if r['face'] == outer] == (
        [1] if n in (10, 12) else [])
    if n == 3:
        # All four rectangles are active. A symmetric triangular drawing
        # keeps each one bounded, with two diamond-shaped faces at center.
        xy = np.array([
            [410,255], [500,330], [410,405], [500,180], [590,405], [590,255],
            [385,495], [500,480], [310,140], [225,270], [690,140], [615,495],
            [436,680], [0,0], [775,270], [1000,0], [564,680], [500,1000]
        ])/1000
    else:
        start = embedding(boundary, lap)
        _, z = draw(f, data, outer, start)
        xy = orient(z, boundary, n)
    assert valid(rings, xy, outer)
    clearance = margins(f, data, xy, outer)
    assert clearance is not None and np.all(clearance > [36, 24, 50, 65]), (n, clearance)
    return dict(xy=xy.tolist(), outer=outer), clearance


def main():
    forms = json.loads((TMP/'cycles-index.json').read_text())['templates']
    result, checks = {}, []
    for f in forms:
        result[f['id']], distances = layout(f)
        checks.append(distances)
    assert len(forms) == len(result) == 12
    (TMP/'cycles-layout.json').write_text(json.dumps(result, separators=(',', ':'))+'\n')
    print('Verified twelve strictly convex drawings at SVG precision, minimum clearance'
          ' for pentagons, rectangles, contact to label, contact to contact',
          np.min(checks, axis=0).round(2))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    main()
