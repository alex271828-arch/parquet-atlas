"""Recheck multiplicity, weak convexity and variance for the finite catalogue.

Run python -B research/srp_plan_checks.py with the project's dependencies.
This check presupposes the coordinate and classification records.
"""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "atlas")]
from srp.coordinates.arithmetic import constant_values, evaluate, symbols_for
from flint import arb, ctx
import sympy as sp


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def points(table):
    variables = symbols_for(table)
    values = constant_values(table, variables, exact=False)

    @lru_cache(None)
    def value(expr):
        x = evaluate(sp.sympify(expr, locals=variables), values, False)
        check(x.is_finite(), expr)
        return x

    return [tuple(value(c) for c in v["coordinates"]) for v in table["vertices"]]


def diff(u, v):
    return tuple(x - y for x, y in zip(u, v))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def det(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3]) for i in range(3)
    )


def variance(p):
    n = len(p)
    mean = tuple(sum(col) / n for col in zip(*p))
    return sum(dot(v, v) for v in p) / n - dot(mean, mean)


def inside(p, i, triangles):
    # A tetrahedron inside the hull of the other points. A weighted
    # average of those points is a permitted fourth vertex.
    for power in [1, 2, 3]:
        w = [(j + 1) ** power if j != i else 0 for j in range(len(p))]
        z = tuple(dot(w, col) / sum(w) for col in zip(*p))
        x = diff(p[i], z)
        for t in triangles:
            if i in t:
                continue
            a, b, c = (diff(p[j], z) for j in t)
            d = det(a, b, c)
            if d.contains(0):
                continue
            weights = (det(x, b, c) / d, det(a, x, c) / d, det(a, b, x) / d)
            if all(q > 0 for q in weights) and sum(weights) < 1:
                return True
    return False


def verify_one(record):
    p = points(record["exact_coordinate_display"])
    tag = record["identifier"]
    weak = record["weak_convexity"]["is_weakly_convex"]
    # Numerical data suggest directions or trial triangles. Only strict
    # inequalities on real balls are accepted.
    if weak:
        normals = record["weak_convexity"]["separating_normals"]
        check(len(p) == len(normals), tag)
        for i, normal in enumerate(normals):
            normal = tuple(round(10**8 * x) for x in normal)
            heights = [dot(normal, q) for q in p]
            check(all(heights[i] > h for j, h in enumerate(heights) if j != i), (tag, i))
    else:
        check(any(inside(p, i, record["hull_triangles"]) for i in record["interior_vertices"]), tag)
    return weak, variance(p)


def check_map(shape):
    rows = [(r, *verify_one(r)) for r in shape["realizations"]]
    by_id = {r["identifier"]: (r, v) for r, _, v in rows}
    check(len(rows) == len(by_id) == shape["realization_count"], shape["map_id"])
    if shape["map_id"] == "4.[23]":
        # Bounds for the two realizations in the variance example.
        for index, floor in enumerate((8824, 8783), 1):
            tag = f"4.[23].{index}"
            check(floor < 10000 * by_id[tag][1] < floor + 1, tag)
    if shape["map_id"] == "5.[57]":
        gap = by_id["5.[57].1"][1] - by_id["5.[57].4"][1]
        check(7053 < 100000 * gap < 7054, "variance gap example")
    # Take one representative of each orbit of reflection, using the
    # classified mirror correspondence. Interval overlap is a cross-check.
    representatives = []
    for r, _, v in rows:
        tag = r["identifier"]
        partner = r.get("mirror_identifier")
        check(bool(partner) == r["swift"]["chiral"], tag)
        if partner:
            s, u = by_id[partner]
            check(s.get("mirror_identifier") == tag and partner != tag and u.overlaps(v), tag)
            if partner < tag:
                continue
        representatives.append((tag, v))
    winner, top = max(representatives, key=lambda row: float(row[1].mid()))
    for tag, v in representatives:
        if tag != winner:
            check(top > v, (winner, tag))
    yes = [(r, v) for r, ok, v in rows if ok]
    others = [(r, v) for r, ok, v in rows if not ok]
    check(len(yes) <= 2, shape["map_id"])
    if len(yes) == 1:
        check(not yes[0][0]["swift"]["chiral"], shape["map_id"])
    if len(yes) == 2:
        # Reflection preserves weak convexity. On a complete list of proper
        # classes two weakly convex chiral entries necessarily form a pair.
        for (r, v), (s, u) in (yes, yes[::-1]):
            check(
                r["swift"]["chiral"]
                and r["mirror_identifier"] == s["identifier"]
                and v.overlaps(u),
                shape["map_id"],
            )
    gaps = []
    for r, v in yes:
        for s, u in others:
            pair = r["identifier"], s["identifier"]
            check(v - u > arb(7) / 100, pair)
            gaps.append((v - u, pair))
    if yes:
        check(winner in {r["identifier"] for r, _ in yes}, winner)
    return len(yes), gaps, len(representatives), winner


def main():
    ctx.prec = 384
    folder = ROOT / "output/atlas-1.62"
    raw = (folder / "SRP Atlas.html").read_bytes()
    check(
        sha256(raw).hexdigest()
        == json.loads((folder / "summary.json").read_bytes())["html_sha256"],
        "Atlas digest",
    )
    data = json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])
    counts = Counter()
    gaps = []
    none = []
    competing = 0
    full_comparisons = 0
    sizes = {}
    exceptions = {}
    for shape in data["shapes"]:
        number, results, full, winner = check_map(shape)
        sizes[shape["map_id"]] = (shape["realization_count"], full)
        if not number:
            none.append(shape["map_id"])
            exceptions[shape["map_id"]] = (full, winner)
        counts[number] += 1
        competing += bool(results)
        if number:
            full_comparisons += full - 1
        gaps.extend(results)
    check(
        len(sizes) == 335 and tuple(map(sum, zip(*sizes.values()))) == (1428, 1176),
        "catalogue totals",
    )
    for i, kind in enumerate(("proper", "full")):
        for most in sorted({n[i] for n in sizes.values()}, reverse=True)[:2]:
            print(kind, most, [tag for tag, n in sizes.items() if n[i] == most])
    print("Unique variance maximizers up to reflection", len(sizes))
    print("Without weak convexity (full count, maximizer)", exceptions)
    print("Weakly convex proper classes per map", dict(counts))
    print("Maps without one", none)
    print("Maps with competition, full and proper comparisons", competing, full_comparisons, len(gaps))
    print("Smallest observed gap", min(gaps, key=lambda t: float(t[0].mid())))


if __name__ == "__main__":
    main()
