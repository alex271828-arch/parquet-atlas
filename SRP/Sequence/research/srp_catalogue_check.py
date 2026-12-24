"""Reproduce the two catalogue tables from the certified Sequence data.

Run with the Sequence dependencies, e.g. python -B research/srp_catalogue_check.py.
Assumes the completeness and proper equivalence decisions of Universal Swift
and the labelled coordinates of Section 8. The separate cut totals at the end
are checked by repeating the numerical search. They are not exact decisions.
"""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import accumulate, combinations
import json
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"

from srp_plan_checks import ROOT, check, ctx, det, diff, dot, inside, points
from srp.coordinates.arithmetic import constant_values, evaluate, symbols_for
from srp_piece_match import _map_orders
from srp_cuts import enumerate_cuts
import sympy as sp


def exact_points(table):
    symbols = symbols_for(table)
    constants = constant_values(table, symbols, exact=True)

    @lru_cache(None)
    def val(text):
        return evaluate(sp.sympify(text, locals=symbols), constants, exact=True)

    return [tuple(map(val, row["coordinates"])) for row in table["vertices"]]


def orientation(p, a, b, c, d):
    return det(diff(p[b], p[a]), diff(p[c], p[a]), diff(p[d], p[a]))


def geometry(faces, r, p):
    # A negative answer to weak convexity needs only one strictly interior
    # vertex. Positive answers require a strict exposing functional for each.
    weak = r["weak_convexity"]
    name = r["identifier"]
    if not weak["is_weakly_convex"]:
        check(any(inside(p, i, r["hull_triangles"]) for i in r["interior_vertices"]), name)
        return 3
    normals = weak["separating_normals"]
    check(len(normals) == len(p), name)
    for i, v in enumerate(normals):
        u = tuple(round(10**8 * a) for a in v)
        height = dot(p[i], u)
        check(all(i == j or height > dot(q, u) for j, q in enumerate(p)), (name, i))

    # Every supporting face contains only its own vertices unless its facet
    # is subdivided. Recompute uncertain signs in the real algebraic field.
    exact, seam = None, False
    for f in faces:
        signs = set()
        for i in range(len(p)):
            if i in f:
                continue
            D = orientation(p, *f[:3], i)
            if D > 0 or D < 0:
                sign = 1 if D > 0 else -1
            else:
                if exact is None:
                    exact = exact_points(r["exact_coordinate_display"])
                sign = orientation(exact, *f[:3], i).sign()
            if sign:
                signs.add(sign)
            else:
                seam = True
            if len(signs) == 2:
                return 2
        check(len(signs) == 1, (name, f))
    return int(seam)


def check_mirrors(faces, records, positions):
    # By completeness, reflection must give some proper class of this map.
    # Disprove every alternative to the recorded one. An overlapping interval
    # is never taken as evidence of equality.
    _, orders = _map_orders(tuple(map(tuple, faces)))
    inverse = {v: i for i, v in enumerate(orders[0])}
    n = len(inverse)
    permutations = [tuple(order[inverse[i]] for i in range(n)) for order in orders]
    pairs = list(combinations(range(n), 2))

    @lru_cache(None)
    def squared(name, a, b):
        p = positions[name]
        v = diff(p[a], p[b])
        return dot(v, v)

    for name, r in records.items():
        target = r.get("mirror_identifier", name)
        check(target in records and records[target].get("mirror_identifier", target) == name, name)
        p = positions[name]
        a, b, c = faces[0][:3]
        d = next(i for i in range(n) if not orientation(p, a, b, c, i).contains(0))
        volume = orientation(p, a, b, c, d)
        for other, q in positions.items():
            if other == target:
                continue
            for g in permutations:
                if not volume.overlaps(-orientation(q, g[a], g[b], g[c], g[d])):
                    continue
                check(any(not squared(name, u, v).overlaps(squared(other, g[u], g[v]))
                          for u, v in pairs), (name, other, g))


def cut_signature(cut):
    return (cut["cycle"], cut["sides"], cut["cap_tilings"])


def main():
    ctx.prec = 384
    folder = ROOT / "output/atlas-1.62"
    raw = (folder / "SRP Atlas.html").read_bytes()
    check(sha256(raw).hexdigest() == json.loads((folder / "summary.json").read_bytes())["html_sha256"],
          "Atlas digest")
    data = json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])
    proper, full, elementary, sizes, passes, cuts = (Counter() for _ in range(6))
    diagnostics = []
    composite = 0
    for shape in data["shapes"]:
        faces = shape["faces"]
        records = {r["identifier"]: r for r in shape["realizations"]}
        check(len(records) == len(shape["realizations"]) == shape["realization_count"], shape["map_id"])
        pos = {k: points(r["exact_coordinate_display"]) for k, r in records.items()}
        check_mirrors(faces, records, pos)
        classes = 0
        for name, r in records.items():
            kind = geometry(faces, r, pos[name])
            check(r["convexity"]["is_convex"] == (kind < 2), name)
            if kind < 2:
                check(bool(r["coplanar_edges"]) == bool(kind), name)
            proper[kind] += 1
            partner = r.get("mirror_identifier", name)
            cs = r["composition"]["cuts"]
            found = enumerate_cuts(shape, r, diagnostics=diagnostics)
            check(list(map(cut_signature, cs)) == list(map(cut_signature, found)), (name, "cuts"))
            composite += bool(cs)
            check(len(cs) == len(records[partner]["composition"]["cuts"]), name)
            check((not cs) == (r["composition"]["classification"] == "elementary"), name)
            for cut in cs:
                check(len(cut["cap_tilings"]) == 1, name)
                cuts[len(cut["cap_tilings"][0])] += 1
            if name <= partner:
                full[kind] += 1
                elementary[kind] += int(not cs)
                classes += 1
        sizes[classes] += 1
        n = max(map(len, faces))
        check(n == int(shape["pass_number"]), shape["map_id"])
        passes[n, "maps"] += 1
        passes[n, "proper"] += len(records)
        passes[n, "full"] += classes
    for n in (11, 9, 7, 10, 8, 6, 5, 4, 3):
        a, b, c = (passes[n, col] for col in ("maps", "proper", "full"))
        print("pass, maps, proper, pairs, full", n, a, b, b-c, c)
    print("Maps by number of full classes", sorted(sizes.items()))
    print("Proper, full, elementary (Atlas, full)")
    for k in range(4):
        print(proper[k], full[k], elementary[k])
    print("Cumulative full", list(accumulate(full[k] for k in range(4))))
    print("Cumulative elementary (numerical)", list(accumulate(elementary[k] for k in range(4))))
    print("Elementary, composite (proper, numerical)", sum(proper.values()) - composite, composite)
    print("Atlas cuts by number of tiles", sorted(cuts.items()))
    print("Numerical kernel tests, negative, minimum absolute clearance",
          len(diagnostics), sum(d < 0 for _, d in diagnostics), min(abs(d) for _, d in diagnostics))


if __name__ == "__main__":
    main()
