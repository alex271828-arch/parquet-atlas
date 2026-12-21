"""Develop the 141 spherical fans in assembly wall order.

Read the certified side cosines from the project metric audit. The last two
fans use their original auxiliary subdivisions so all stored route masks
and the assembly's equilibrium coordinates have the same indices.
"""
import csv
from functools import cache
import json
from math import cos, dist, hypot, pi, sin, sqrt
from pathlib import Path
import sys

OUT = Path(__file__).resolve().parent / "inputs"
sys.path.insert(0, str(OUT / "pp-assembly"))
from routes import PRISM, STRIP, Routes
from tiles import rings

AUX = {PRISM: ("M140", "prism11"), STRIP: ("M141", "slab11")}
NAMES = {
    "M012": "Snub cube",
    "M029": "Snub dodecahedron",
    "M120": "B₃",
    "M131": "H₃",
    "M140": "Eleven-gon prism",
    "M141": "Eleven-gon slab",
}


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    p, q, r = y
    return b * r - c * q, c * p - a * r, a * q - b * p


def unit(v):
    r = hypot(*v)
    assert r > 1e-12
    return [x / r for x in v]


def combine(a, x, b, y):
    return [a * u + b * v for u, v in zip(x, y)]


def triangle_sides(host, chambers):
    """Spherical cosine law on the two auxiliary triangulations."""
    sides = [None] * len(host.k)
    for chamber in chambers:
        assert len(chamber) == 3
        for i, d in enumerate(chamber):
            a, b, c = (2 * pi / host.k[t] for t in chamber[i:] + chamber[:i])
            sides[d] = (cos(c) + cos(a) * cos(b)) / (sin(a) * sin(b))
    return sides


def develop(h, sides):
    """Transport the initial node and outgoing unit tangent along the darts."""
    assert len(sides) == len(h.k)
    poses = {0: ([0., 0., 1.], [1., 0., 0.])}
    todo = [0]
    for d in todo:
        p, t = poses[d]
        a = 2 * pi / h.k[h.n[d]]
        c = sides[d]
        assert -1 < c < 1 and abs(c - sides[h.o[d]]) < 1e-13
        s = sqrt(1 - c * c)
        for e, x, u in (
            (h.n[d], p, combine(cos(a), t, sin(a), cross(p, t))),
            (h.o[d], combine(c, p, s, t), combine(s, p, -c, t)),
        ):
            if e in poses:
                q, v = poses[e]
                assert dist(q, x) + dist(v, u) < 1e-12
            else:
                poses[e] = unit(x), unit(u)
                todo.append(e)
    assert len(todo) == len(h.k)
    return [poses[s[0]][0] for s in h.stars]


def incidence(h, chambers):
    cell = {d: j for j, ring in enumerate(chambers) for d in ring}
    edges = []
    for d, e in enumerate(h.o):
        if d < e:
            assert h.id[d] == h.id[e] == len(edges) and cell[d] != cell[e]
            edges.append([h.node[d], h.node[e], cell[d], cell[e]])
    return edges


def verify(h, chambers, sides, points):
    """Check every angle, wall endpoint, chamber half-space and incidence."""
    assert len(h.stars) + len(chambers) == len(h.k) // 2 + 2
    assert all(abs(hypot(*p) - 1) < 1e-14 for p in points)
    assert all(dist(p, q) > 1e-6 for j, p in enumerate(points) for q in points[:j])
    starts = [points[h.node[d]] for d in range(len(h.k))]
    arc_normals = [unit(cross(p, starts[h.o[d]])) for d, p in enumerate(starts)]
    for d, p in enumerate(starts):
        assert abs(dot(p, starts[h.o[d]]) - sides[d]) < 1e-12
        a, b = arc_normals[d], arc_normals[h.n[d]]
        theta = 2 * pi / h.k[h.n[d]]
        assert abs(dot(a, b) - cos(theta)) < 1e-12
        assert abs(dot(cross(a, b), p) - sin(theta)) < 1e-12
    for ring in chambers:
        for d in ring:
            assert all(dot(arc_normals[d], starts[t]) < -1e-8
                       for t in ring if t not in (d, h.n[h.o[d]]))


@cache
def _routes():
    return Routes()


@cache
def _special_masks(source):
    found = set()
    for i, row in enumerate(_routes().data, 1):
        if source in row:
            (sites, walls, extra), = row[source]
            assert not sites and not extra and _routes().a.block(i)["types"] == 1
            found.add(walls)
    top = max(found, key=int.bit_count)
    # All published placements fit the SAME shortened host.
    assert len(found) == {PRISM: 14, STRIP: 17}[source]
    assert all((m & top) == m for m in found)
    return top, found


def place_special(source, wall_mask):
    """Keep the assembly's placement, which already fits the shortened host."""
    if wall_mask not in _special_masks(source)[1]:
        raise ValueError("No such special route")
    return wall_mask


def build_hosts():
    if not __debug__:
        raise RuntimeError("Enable assertions to verify spherical development")
    audit = json.loads((OUT / "pp-seeds/tiles/audit-data.json").read_text())
    # Each entry is a decimal or a string of the form '[midpoint +/- radius]'.
    cosines = [float(s.lstrip("[").split()[0]) for s in audit["vals"]]
    with (OUT / "pp-assembly/crosswalk.csv").open() as f:
        ids = {r["generated"]: r["project"] for r in csv.DictReader(f)}
    ids.update({s: v[0] for s, v in AUX.items()})
    result = {}
    for source, name in sorted(ids.items(), key=lambda item: item[1]):
        h = _routes().a.hosts[source]
        chambers = list(rings([h.n[j] for j in h.o]))
        if source in AUX:
            mask, _ = _special_masks(source)
            angular = audit["data"][AUX[source][1]][0]
            assert h.contract(mask) == tuple(map(tuple, angular))
            sides = triangle_sides(h, chambers)
        else:
            mask = (1 << (len(h.k) // 2)) - 1
            angular, labels = audit["data"][name]
            assert list(zip(h.k, h.n, h.o)) == list(map(tuple, angular))
            sides = [cosines[i] for i in labels]
        points = develop(h, sides)
        verify(h, chambers, sides, points)
        result[name] = dict(name=NAMES.get(name, ""), source=source,
                            normals=points, edges=incidence(h, chambers), mask=mask)
    assert list(result) == [f"M{i:03}" for i in range(1, 142)]
    return result


if __name__ == "__main__":
    fans = build_hosts()
    print("Verified", len(fans), "maximal fans and both auxiliary subdivisions.")
