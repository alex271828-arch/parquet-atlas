"""Produce the ten completed triangle maps for the Parquet Atlas.

Run python3.10 research/parquet_triangles_layout.py after exporting
tmp/triangles-forms.json. The diagram coordinates have y increasing downward.
"""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from parquet_paths_layout import prepare, embedding, draw, valid


def orient(f, center, z, outer):
    """Put A on the left, C above AB and a side of the outer face horizontal."""
    a, b, c = (center[f['nodes']] @ z)[:3]
    v = f['faces'][outer][0]
    sector = 2*np.pi / len(v)
    heading = np.arctan2(*(z[v[1]] - z[v[0]])[::-1])
    angle = np.arctan2(*(b - a)[::-1])
    theta = heading + round((angle - heading) / sector)*sector
    sn, cs = np.sin(theta), np.cos(theta)
    z = z @ np.array([[cs, -sn], [sn, cs]])
    y = center[f['nodes']] @ z[:, 1]
    if y[2] > y[:2].mean():
        z[:, 1] *= -1
    return ((z - (z.max(0) + z.min(0))/2) / np.ptp(z, axis=0).max() + .5).round(6)


def score(f, center, xy, outer, distortion):
    """Prefer central triangles with a clear extension to the side."""
    points = center[f['nodes']] @ xy
    a, b, c = points[:3]
    x, y = (a + b)/2
    height = y - c[1]
    value = distortion + 7*(len(set(f['faces'][outer][1])) > 1)
    value += 100*abs(a[1] - b[1]) + 45*abs(c[0] - x)
    value += 50*max(height - .26, .19 - height, 0)
    value += 30*np.linalg.norm(points.mean(0) - .5)
    if len(points) > 3:
        value += 130*max(.16 - (a[0] - points[3, 0]), 0)
    if f['shape'] == 15:
        value += 130*max(.16 - (points[4, 0] - b[0]), 0)
    if f['shape'] == 16:
        value += 130*max(.12 - (points[3, 0] - points[4, 0]), 0)
    return value


def check(f, rings, center, xy, outer):
    """Verify strict convexity and space for all labels at SVG precision."""
    pts = (600*xy).round(2)
    assert valid(rings, pts / 600, outer)
    labels = (center[f['nodes']] @ pts).round(2)
    a, b, c = labels[:3]
    assert a[0] < c[0] < b[0] and c[1] < min(a[1], b[1])
    if len(labels) > 3:
        assert labels[3, 0] < a[0]
    if f['shape'] == 15:
        assert labels[4, 0] > b[0]
    if f['shape'] == 16:
        assert labels[4, 0] < labels[3, 0]
    vertices = pts[np.array([rings[i] for i in f['nodes']])]
    side = np.roll(vertices, -1, axis=1) - vertices
    normal = side[:, :, ::-1]*[-1, 1]
    dist = abs(np.sum((labels[:, None] - vertices)*normal, axis=2))
    clearance = (dist/np.linalg.norm(side, axis=2)).min()
    contacts = pts[f['points']]
    contact_label = np.linalg.norm(labels[:, None] - contacts, axis=2).min()
    distances = np.linalg.norm(contacts[:, None] - contacts, axis=2)
    contact_pair = distances[np.triu_indices(len(contacts), 1)].min()
    assert clearance > 40 and contact_label > 53 and contact_pair > 60
    return clearance, contact_label, contact_pair


def layout(f):
    data = prepare(f)
    rings, center, lap, _ = data
    choices = []
    for i, (vertices, word) in enumerate(f['faces']):
        if len(vertices) < 4 or 5 in word or set(vertices) & set(f['points']):
            continue
        z = embedding(vertices, lap)
        distortion, z = draw(f, data, i, z)
        xy = orient(f, center, z, i)
        if valid(rings, xy, i):
            choices.append((score(f, center, xy, i, distortion), i, xy))
    _, outer, xy = min(choices, key=lambda x: x[0])
    margins = check(f, rings, center, xy, outer)
    return dict(xy=xy.tolist(), outer=outer), margins


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--forms', type=Path, default=Path('tmp/triangles-forms.json'))
    cli.add_argument('--out', type=Path, default=Path('tmp/triangles-layout.json'))
    args = cli.parse_args()
    result, margins = {}, []
    for f in json.loads(args.forms.read_text()):
        result[f['id']], distances = layout(f)
        margins.append(distances)
    assert len(result) == len(margins) == 10
    args.out.write_text(json.dumps(result, separators=(',', ':')) + '\n')
    print('Ten strictly convex drawings. Minimum label clearance, contact to label, contact to contact',
          np.min(margins, axis=0).round(2))


if __name__ == '__main__':
    main()
