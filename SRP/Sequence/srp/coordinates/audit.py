"""Reread a full export, compare labelled geometry to Swift with Arb and check indexes."""

import argparse
import json
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree as ET

from flint import arb, ctx

from srp.exact.algebraic import arb_of
from srp.exact.roots import parse as parse_exact

from .arithmetic import constant_values, scalar_reader, symbols_for
from .export import atomic, definitions_html, documents, expression_mathml, materialize
from .inputs import cached, identifier, read_maps, selection, table_job


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


@lru_cache(maxsize=8192)
def ball(text):
    return arb_of(parse_exact(text))


def source_points(b):
    if "coordinates" in b:
        return [tuple(map(ball, p)) for p in b["coordinates"]]
    return [tuple(arb(lo).union(arb(hi)) for lo, hi in row) for row in b["coordinate_boxes"]]


def read_table(t):
    """Check the displayed markup and evaluate the formulas in Arb."""
    names = symbols_for(t)
    ET.fromstring("<div>" + definitions_html(t["constants"]) + "</div>")
    for text in {x for v in t["vertices"] for x in v["coordinates"]}:
        ET.fromstring(expression_mathml(text))
    values = constant_values(t, names, exact=False)
    scalar = scalar_reader(names, values, exact=False)
    return [tuple(map(scalar, v["coordinates"])) for v in t["vertices"]]


def volume(p, indices):
    a, *others = (p[i] for i in indices)
    u, v, w = ([s - t for s, t in zip(b, a)] for b in others)
    return sum(
        u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3])
        for i in range(3)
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
    maps = list(read_maps(source, inputs, cases))
    require(
        json.loads((out / "selection.json").read_bytes()) == selection(maps),
        "Selection mismatch",
    )
    tables = {}
    for m in maps:
        for b in m["realizations"]:
            job = table_job(m, b, out / "tables")
            table = cached(job)
            require(table is not None, f"Missing table {job.path}")
            tables[table["identifier"]] = table

    records = materialize(maps, tables)
    _, files = documents(records)
    for name, text in files.items():
        require((out / name).read_bytes() == text.encode("utf-8"), f"{name} mismatch")
    stats = Counter()
    with ctx.workprec(384):
        for m in maps:
            for b in m["realizations"]:
                stats.update(check_geometry(m["faces"], b, tables[identifier(m, b)]))
    return dict(
        precision_bits=384,
        maps=len(maps),
        realizations=len(tables),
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
