"""Reread a full export, compare labelled geometry to Swift with Arb and check indexes."""

import argparse
import csv
import json
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree as ET

import sympy as sp
from flint import arb, ctx

from atlas_api import constant_values, enclosure, evaluate, parse_exact, symbols_for
from export import _viewer, definitions_html, expression_mathml, materialize
from inputs import read_maps
from jobs import atomic, cached, identifier, table_job
from main import map_key


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


@lru_cache(maxsize=8192)
def ball(text):
    return enclosure(parse_exact(text))


def source_points(b):
    if "coordinates" in b:
        return [tuple(map(ball, p)) for p in b["coordinates"]]
    return [tuple(arb(lo).union(arb(hi)) for lo, hi in row) for row in b["coordinate_boxes"]]


def read_table(t):
    # Parse the same restricted scalar language as the typesetter before
    # evaluating the definitions from the engine's output.
    names = symbols_for(t)
    require(
        len(names) == sum(len(c.get("names", [None])) for c in t["constants"]),
        "Duplicate definition",
    )
    ET.fromstring("<div>" + definitions_html(t["constants"]) + "</div>")
    values = constant_values(t, names, exact=False)

    @lru_cache(None)
    def scalar(s):
        ET.fromstring(expression_mathml(s))
        if s in values:
            return values[s]
        if s.startswith("-") and s[1:] in values:
            return -values[s[1:]]
        return evaluate(sp.sympify(s, locals=names), values, False)

    return [tuple(map(scalar, v["coordinates"])) for v in t["vertices"]]


def volume(p, indices):
    a, *others = (p[i] for i in indices)
    u, v, w = ([s - t for s, t in zip(b, a)] for b in others)
    return sum(
        u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3]) for i in range(3)
    )


def check_geometry(faces, b, t):
    before = source_points(b)
    after = read_table(t)
    n = len(before)
    name = t["identifier"]
    require(
        all(x.is_finite() and x.rad() < 1e-35 for p in after for x in p),
        f"{name} insufficient precision",
    )
    if t["source"] == "isolated":
        for v, box in zip(after, b["coordinate_boxes"]):
            require(
                all(arb(lo) < x < arb(hi) for x, (lo, hi) in zip(v, box)),
                f"{name} joint reconstruction outside Swift box",
            )

    def d2(coords, i, j):
        return sum((a - b) ** 2 for a, b in zip(coords[i], coords[j]))

    for i, j in combinations(range(n), 2):
        require(d2(before, i, j).overlaps(d2(after, i, j)), f"{name} distance {i} {j}")
    edges = {tuple(sorted((i, j))) for f in faces for i, j in zip(f, f[1:] + f[:1])}
    for i, j in edges:
        require(d2(after, i, j).overlaps(arb(1)), f"{name} edge {i} {j}")
    first = faces[0][:3]
    for i in range(n):
        if i in first:
            continue
        v, w = (volume(p, first + [i]) for p in (before, after))
        if 0 not in v and 0 not in w:
            require(v.overlaps(w), f"{name} signed volume")
            break
    else:
        raise ValueError(f"{name} no oriented tetrahedron")
    return Counter(vertices=n, edges=len(edges), pairs=n * (n - 1) // 2, orientations=1)


def check(source, out, inputs=None, cases=None):
    ctx.prec = 384
    maps = sorted(read_maps(source, inputs), key=map_key)
    if cases:
        require(set(cases) <= {m["case"] for m in maps}, "Unknown case in selection")
        maps = [m for m in maps if m["case"] in cases]
    with (out / "catalogue.csv").open() as f:
        index = list(csv.DictReader(f))
    require(len(index) == len(maps), "Map count")
    for m, row in zip(maps, index):
        require(all(str(m[k]) == v for k, v in row.items()), "Wrong catalogue row")
    with (out / "realizations.csv").open() as f:
        classes = list(csv.DictReader(f))
    exports = json.loads((out / "coordinates.json").read_bytes())
    all_tables = {}
    stats = Counter()
    for m in maps:
        for b in m["realizations"]:
            job = table_job(m, b, out / "tables")
            t = cached(job)
            require(t is not None and identifier(m, b) == t["identifier"], "Missing or wrong table")
            row = classes[len(all_tables)]
            require(
                row["identifier"] == t["identifier"]
                and row["file"] == str(job[-1].relative_to(out))
                and row["candidate_id"] == m["candidate_id"]
                and int(row["swift_id"]) == b["id"],
                "Wrong class index",
            )
            all_tables[t["identifier"]] = t
            stats.update(check_geometry(m["faces"], b, t))
    require(len(classes) == len(all_tables), "Class count")
    assembled = materialize(maps, all_tables)
    require(exports == [m for m in assembled if m["proper_count"]], "Combined export mismatch")
    require(
        (out / "coordinates.html").read_text() == _viewer(all_tables.values()), "Viewer mismatch"
    )
    return dict(
        precision_bits=ctx.prec,
        maps=len(maps),
        realizations=len(all_tables),
        **stats,
        check="Arb interval consistency, labelled distances, unit edges, orientation, order and export integrity",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--case", action="append", help="Restrict to one map (repeatable)")
    args = parser.parse_args()
    result = check(args.source, args.out, args.inputs, args.case)
    summary = json.dumps(result, indent=2) + "\n"
    atomic(args.out / "audit.json", summary)
    print(summary)
