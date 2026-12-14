"""Cut-open drawings of the completed Two disjoint diamonds templates.

Read both patches left to right, uppercase above lowercase. The patches meet
along rim path 234567, with a cut along 7012. For the belt template, the
five middle rectangles separate the patches and the three others fold over
the upper patch's outer rim. Two extra cuts separate the ends of these two
strips. Positions describe the combinatorics, not intrinsic face angles.

Run from CRP with python3.10 research/parquet_diamond_template.py.
The renderer uses the face order of parquet_two_diamonds.template_faces.
"""
from itertools import combinations
from math import dist
from pathlib import Path
import json

from parquet_two_diamonds import EDGES, NAMES, template_faces, templates

# Symmetric construction about x=300. For every signed word the sites stay
# fixed as the neighboring faces gain or lose corners.
P = {'1': (92, 292), '2': (5, 0), '3': (159, 0), '4': (223, 0),
     'p': (203, 83), 'r': (300, 120), 's': (184, 150), 'w': (129, 159),
     'u': (134, 247), 'y': (197, 210)}
for key, other in zip('1234pswuy', '0765qtxvz'):
    x, y = P[key]
    P[other] = (600-x, y)
FLAP = {'0': (535, 334), '1': (65, 334), '2': (-29, 15), '7': (629, 15)}
PENTAGONS = (4, 5, 6, 7, 18, 19, 20, 21)


def drawing(word):
    def point(v, patch, flap=False):
        x, y = (FLAP if flap and v[-1] == '-' else P)[v[0]]
        if word == 'R':
            y = 24 + .82*y
            h = 1 if flap or patch == '+' else -1
            return [round(300 + .9*(x-300), 2), round(317 - h*y, 2)]
        if len(v) > 1 and v[0].isdigit():
            # The primed rim vertices form the short base on the chosen disk.
            inset = 26 if v[0] in '45' else 42
            x += inset if int(v[0]) % 2 == 0 else -inset
            y += 30
        return [x, 300-y if patch == '+' else 300+y]

    rings, angles = [], []
    for i, face in enumerate(template_faces(word)):
        def location(v):
            patch = '+' if i < 14 else '-' if i < 28 else v[-1]
            return point(v, patch, word == 'R' and i in (28, 29, 35))
        rings.append([location(v) for v, k in face])
        angles.append([k for v, k in face])

    contacts = [point(v, h) for h in '+-' for v in 'pqtsr']
    labels = [[round(sum(col)/5, 2) for col in zip(*rings[i])] for i in PENTAGONS]
    for h, sign, offset, spine in [('+', 1, 0, 4), ('-', -1, 4, 9)]:
        # Center B and D inside their pentagons, clear of the BD marker.
        split = word == 'R' or word[1] == h
        mid = contacts[spine][1]
        labels[offset+1][1] = round(mid + sign*(53 if split else 62), 2)
        labels[offset+3][1] = round(mid - sign*(47 if word == 'R' else 53), 2)
    return dict(faces=rings, angles=angles, labels=labels, contacts=contacts)


def verify(word, d):
    """Check strict convexity, pairwise separation and interactive clearance."""
    faces, points, labels = d['faces'], d['contacts'], d['labels']

    def turn(a, b, c):
        return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])

    def sides(f):
        return zip(f, f[1:]+f[:1])

    def separates(f, g):
        return any(all(turn(a, b, c) >= -1e-7 for c in g) for a, b in sides(f))

    for f in faces:
        assert all(0 <= x <= 600 for p in f for x in p)
        assert all(turn(a, b, c) < 0 for a, b in sides(f) for c in f if c not in (a, b))
    for f, g in combinations(faces, 2):
        assert separates(f, g) or separates(g, f)
    for i, center in zip(PENTAGONS, labels):
        assert all(-turn(a, b, center) > 25*dist(a, b) for a, b in sides(faces[i]))
    for p, edge in zip(points, EDGES):
        assert sorted(NAMES[i] for i, f in enumerate(PENTAGONS) if p in faces[f]) == list(edge)
    clearance = min(dist(a, b) for a, b in combinations(points+labels, 2))
    assert clearance >= 47
    print(f'{word:>3}  {len(faces)} convex cells  minimum marker spacing {clearance:g}')


if __name__ == '__main__':
    data = {w: drawing(w) for w in templates()}
    for w, d in data.items():
        verify(w, d)
    Path('tmp/diamond-layout.json').write_text(json.dumps(data, separators=(',', ':')))
