"""Open the three arms of J61 simultaneously and verify a d=3 realization.

Use the exact parent coordinates in openings/sources.py. All new transverse
edges have length one. Increase the three trapezoid long bases to two and
the three edges between 555 vertices to the golden ratio.
"""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "openings"))
from grow import compatible_maps, describe
from links import domains, geometry, times
from sources import PHI, Q, cross, dot, parent, sub


def sectors(turns, v, start):
    """Read incident faces starting with the one traversing v -> start."""
    u = start
    for _ in turns[v]:
        face, _, u = turns[v][u]
        yield face
    assert u == start


def open_tripod(faces, xyz):
    _, turns = geometry(faces, xyz)
    apex = {v for v, row in turns.items() if sorted(t[1] for t in row.values()) == [3]*5}
    pent = {v for v, row in turns.items() if sorted(t[1] for t in row.values()) == [5]*3}
    center, = (v for v in pent if all(apex.intersection(turns[w]) for w in turns[v]))
    # The independent equality-opening test allows only the unchanged J61.
    assert [describe(s) for s in compatible_maps(faces, domains(faces, xyz))] == [((), ())]

    # Label each copy by its central pentagon. Each arm c-w-a separates
    # two such labels all the way out to its cut on the opposite triangle.
    slots, link, extra = {}, {}, []
    for w in turns[center]:
        a, = apex.intersection(turns[w])
        left = turns[center][w][0]
        right = turns[w][center][0]
        slots[center, left] = [left]
        link[right] = left
        ring = list(sectors(turns, w, a))
        assert len(ring) == 4 and ring[1:3] == [left, right]
        for i, color in zip(ring, (left, left, right, right)):
            slots[w, i] = [color]
        for i, colors in zip(sectors(turns, a, w),
                             ([right], [right], [left, right], [left], [left])):
            slots[a, i] = colors
        for u, v in ((center, w), (w, a)):
            extra.append(([(v, left), (u, left), (u, right), (v, right)], [4]*4))
    k = min(link)
    extra.append(([(center, j) for j in (k, link[k], link[link[k]])], [3]*3))

    result = []
    for i, (vs, word) in enumerate(faces):
        vertices, labels = [], []
        for v, angle in zip(vs, word):
            colors = slots.get((v, i), [-1])
            vertices.extend((v, j) for j in colors)
            labels.extend([angle] if len(colors) == 1 else [6, 6])
        result.append((vertices, labels))
    return result + extra


def realize(faces, xyz):
    # In each cut triangle the new short base points along the opposite
    # parent edge. Copy that unit direction down both rectangles.
    transverse, long_bases = {}, set()
    stars = defaultdict(list)
    for vs, word in faces:
        for v, angle in zip(vs, word):
            stars[v].append(angle)
        if 6 in word:
            j, = (i for i in range(4) if word[i-1] == word[i] == 6)
            left, right = vs[j-1][1], vs[j][1]
            a, b = vs[j-2], vs[(j+1) % 4]
            delta = sub(xyz[b[0]], xyz[a[0]])
            transverse[left, right] = delta
            transverse[right, left] = times(-1, delta)
            long_bases.add(frozenset((a, b)))

    assert not any(word == [3]*5 for word in stars.values())
    adj = defaultdict(dict)
    lengths = Counter()
    for vs, _ in faces:
        for a, b in zip(vs, vs[1:] + vs[:1]):
            if a[0] == b[0]:
                unit = transverse[a[1], b[1]]
            else:
                unit = sub(xyz[b[0]], xyz[a[0]])
            assert dot(unit, unit) == 1 and b not in adj[a]
            length = 1
            if frozenset((a, b)) in long_bases:
                length = 2
            elif stars[a] == stars[b] == [5]*3:
                length = PHI
            adj[a][b] = times(length, unit)
            lengths[length] += 1
    assert lengths == {1: 108, 2: 6, PHI: 6}
    origin = min(adj)
    pos = {origin: (Q(0),)*3}
    queue = [origin]
    for a in queue:
        for b, delta in adj[a].items():
            assert adj[b][a] == times(-1, delta)
            point = tuple(x+y for x, y in zip(pos[a], delta))
            if b not in pos:
                pos[b] = point
                queue.append(b)
            assert pos[b] == point
    assert len(pos) == len(adj) == 31
    return pos


def verify(faces, pos):
    cos = {3: Q(1, 2), 4: 0, 5: (1-PHI)/2, 6: -Q(1, 2)}
    types = Counter(tuple(sorted(word)) for _, word in faces)
    assert types == {(3,)*3: 13, (4,)*4: 6, (5,)*5: 9, (3, 3, 6, 6): 3}
    assert all(word[0] != word[2] for _, word in faces if 6 in word)
    for vs, word in faces:
        p = [pos[v] for v in vs]
        normal = cross(sub(p[1], p[0]), sub(p[2], p[0]))
        for v, point in pos.items():
            h = dot(normal, sub(point, p[0]))
            assert (h == 0 if v in vs else h < 0)
        for j, angle in enumerate(word):
            a = sub(p[j-1], p[j])
            b = sub(p[(j+1) % len(p)], p[j])
            assert dot(cross(b, a), normal) > 0
            t, c = dot(a, b), cos[angle]
            assert t*c >= 0 and t*t == c*c*dot(a, a)*dot(b, b)


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    original, xyz = parent("Dodecahedron", (0, 7, 9))
    faces = open_tripod(original, xyz)
    pos = realize(faces, xyz)
    verify(faces, pos)
    index = {v: i for i, v in enumerate(sorted(pos))}
    return dict(source="J61", p=9, u=0, d=3,
                faces=[([index[v] for v in vs], word) for vs, word in faces],
                field=dict(sqrt5="sqrt(5)", q="sqrt((5+sqrt5)/2)"),
                coordinates=[[str(t).replace("+-", "-") for t in pos[v]] for v in index])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    record = run()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(record, indent=2) + "\n")
    print("Verified J61 tripod, 31 vertices, 60 edges and 31 facets.")
