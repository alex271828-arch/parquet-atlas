"""Bare right prisms for the sixteen mixed faces preceding pass B.

Use the same sections as the attached examples wherever available. For four
other sections replay the tiled lower polygons of the TTTTTT slab witnesses.
The 30-heptagon is a pentagon with two exterior equilateral triangles.
"""

import cmath
import hashlib
import json
from math import pi
from pathlib import Path

import parquet_decagon_333_witnesses as symmetric
import parquet_eleven_333_witnesses as eleven
import parquet_nonagon_333_witnesses as nonagon
import parquet_unequal_decagon_witnesses as unequal
from parquet_f_cap_witnesses import canonical_map


OUT = Path(__file__).resolve().parents[1] / "output"


def _read(file):
    return json.loads((OUT / f"parquet-{file}.json").read_text())


def _seeds():
    rows = _read("grand-reconciliation")["passes"]
    assert rows[16]["name"] == "B"
    return {row["name"]: row["word"] for row in rows[:16]}


def _hash(faces, angles):
    code = canonical_map(list(zip(faces, angles)))
    return hashlib.sha256(repr(code).encode("ascii")).hexdigest()


def _extrude(name, word, outline, tiles, height):
    """Clockwise lower cycle, counterclockwise top and outward walls."""
    n = len(word)
    assert n == len(outline)
    bottom = list(range(n))
    top = list(range(2*n-1, n-1, -1))
    faces = [bottom, top]
    angles = [word, word[::-1]]
    for i in bottom:
        j = (i + 1) % n
        faces.append([j, i, i+n, j+n])
        angles.append([4]*4)

    def xyz(ring, z):
        return [[v.real, v.imag, z] for v in ring]

    return {
        "pass": name, "vertices": xyz(outline, 0) + xyz(outline, height),
        "faces": faces, "angles": angles, "bases": [0, 1], "height": height,
        "tiles": {0: [xyz(t, 0) for t in tiles],
                  1: [xyz(t[::-1], height) for t in tiles]},
        "hash": _hash(faces, angles),
    }


def _heptagon(word):
    # Side 1 and side 3 of the clockwise pentagon carry the triangles.
    pentagon = [cmath.exp(-2j*pi*i/5) for i in range(5)]
    scale = abs(pentagon[1]-pentagon[0])
    pentagon = [p/scale for p in pentagon]
    outline, tiles = [], [pentagon]
    for i, p in enumerate(pentagon):
        outline.append(p)
        if i in (1, 3):
            q = pentagon[i+1]
            tip = p+(q-p)*cmath.exp(1j*pi/3)
            tiles.append([p, tip, q])
            outline.append(tip)
    return _extrude("30-heptagon", word, outline, tiles, 1)


def _tiled_prism(name, word, lengths, certificate, height):
    # Do all boundary cancellation and tile placement in Z[zeta_12].
    # Use its conjugate embedding so the lower cycle points outward.
    tiles = []
    for p, direction, n in eleven.verify_tiling(lengths, certificate):
        tile = []
        for j in range(n):
            tile.append(p)
            p = eleven.walk(p, (direction+j*(12//n)) % 12)
        tiles.append(tile)

    p, outline = eleven.ORIGIN, []
    active = [i for i, length in enumerate(lengths) if length]
    for i in active:
        outline.append(p)
        for _ in range(lengths[i]):
            p = eleven.walk(p, i)
    assert p == eleven.ORIGIN
    turns = [(d-active[i-1]) % 12 for i, d in enumerate(active)]
    assert all(12 % d == 0 for d in turns)
    labels = [12//d for d in turns]
    start = next(i for i in range(len(labels)) if labels[i:]+labels[:i] == word)
    outline = outline[start:] + outline[:start]

    roots = [cmath.exp(-1j*pi*i/6) for i in range(4)]

    def embed(ring):
        return [sum(a*z for a, z in zip(q, roots)) for q in ring]

    return _extrude(name, word, embed(outline), [embed(t) for t in tiles], height)


def _unattached(seeds):
    """Eight passes with a bare prism but no wall attachments."""
    yield _heptagon(seeds["30-heptagon"])
    for name, source in (("right octagon", "right-octagon"),
                         ("G", "right-heptagon"), ("S", "symmetric-hexagon")):
        row, = _read(source+"-closures")["types"]
        prism = _tiled_prism(name, seeds[name], row["base_lengths_in_30_degree_directions"],
                             row["base_unit_tiling"], row["height"])
        assert prism["hash"] == row["unmarked_map_sha256"]
        yield prism

    # Choose the first layer with all six shrinking panels triangular.
    # The unequal decagon's height-one model agrees with its prism register.
    certificates = (
        ("mixed eleven-gon", eleven, next(lower for rim, lower, _ in eleven.CERTIFICATES
                                           if not any(rim)), 2),
        ("symmetric decagon", symmetric, symmetric.CERTIFICATES["TTTTTT"][1], 2),
        ("unequal decagon", unequal, unequal.CERTIFICATES["TTTTTT"][0], 1),
        ("mixed nonagon", nonagon, nonagon.CERTIFICATES["TTTTTT"][0], 2),
    )
    for name, module, proof, height in certificates:
        lengths = eleven.interleave((1,)*6, module.GROWING_BASE)
        prism = _tiled_prism(name, seeds[name], lengths, proof, height)
        if module is unequal:
            archived, = (r for r in _read("unequal-decagon-closures")["types"]
                         if r["closure"] == "right_prism")
            assert prism["hash"] == archived["unmarked_map_sha256"]
        yield prism


def _check(row, word):
    """A bare prism is uniquely specified by its two copies of the seed."""
    n = len(word)
    faces = [list(range(n)), list(range(n, 2*n))]
    for i in range(n):
        j = (i+1) % n
        faces.append([i, j, j+n, i+n])
    expected = _hash(faces, [word, word] + [[4]*4 for _ in range(n)])
    assert expected == row["hash"] == _hash(row["faces"], row["angles"])
    assert row["angles"][0] == word and row["bases"] == [0, 1]
    assert set(row["tiles"]) == {0, 1}


def bases():
    """Return one tiled right prism per early pass, in ledger order."""
    from parquet_prisms_walls import bare_prisms

    seeds = _seeds()
    rows = [*_unattached(seeds), *bare_prisms()]
    by_name = {row["pass"]: row for row in rows}
    assert by_name.keys() == seeds.keys() and len(rows) == 16
    for name, word in seeds.items():
        _check(by_name[name], word)
    return [by_name[name] for name in seeds]


if __name__ == "__main__":
    import numpy as np
    from shapely.geometry import Polygon
    from shapely.ops import unary_union

    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    for prism in bases():
        vertices = np.array(prism["vertices"])
        for i, (face, labels) in enumerate(zip(prism["faces"], prism["angles"])):
            points = vertices[face]
            edges = np.roll(points, -1, axis=0) - points
            unit = edges / np.linalg.norm(edges, axis=1)[:, None]
            turns = (unit * np.roll(unit, 1, axis=0)).sum(axis=1)
            assert np.allclose(turns, np.cos(2*pi / np.array(labels)))
            normal = np.cross(unit[0], unit[1])
            others = np.delete(vertices, face, axis=0)
            assert np.max((others - points[0]) @ normal) < -1e-8
            if i in prism["bases"]:
                whole = Polygon(points[:, :2])
                tiles = [Polygon(np.array(t)[:, :2]) for t in prism["tiles"][i]]
                assert abs(sum(t.area for t in tiles)-whole.area) < 1e-8
                assert whole.symmetric_difference(unary_union(tiles)).area < 1e-8
    print("Verified all 16 bare right prisms and their tiled bases.")
