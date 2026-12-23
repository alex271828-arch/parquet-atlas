"""Certify the full uniform-load T inertia in Atlas 1.62, including both hands.

Run with the Sequence dependencies. See README.md for the linear algebra.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from srp_plan_checks import ROOT, check, ctx, det, diff, dot, points, verify_one
from flint import arb, arb_mat


def triangulate(faces):
    # Use the first vertex in the stored cycle. Never reverse a polygon
    # before choosing its diagonals, even when the orientation is reversed.
    triangles = [(f[0], b, c) for f in faces for b, c in zip(f[1:], f[2:])]
    counts = Counter(edge for t in triangles for edge in zip(t, t[1:] + t[:1]))
    check(all(c == 1 and counts[j, i] == 1 for (i, j), c in counts.items()),
          "oriented triangulation incidence")
    return triangles, sorted((i, j) for i, j in counts if i < j)


def equilibrium(p, edges):
    """H is the Gram matrix of the 3n-6 elementary edge loads."""
    n, m = len(p), len(edges)
    check(m == 3*n-6, "edge count")
    incident = [[] for _ in p]
    H, d = arb_mat(m, m), arb_mat(m, 1)
    for e, (i, j) in enumerate(edges):
        v = diff(p[i], p[j])
        d[e, 0] = dot(v, v)
        H[e, e] = 2*d[e, 0]
        incident[i].append((e, v))
        incident[j].append((e, tuple(-x for x in v)))
    for star in incident:
        for (e, u), (f, v) in combinations(star, 2):
            H[e, f] = H[f, e] = dot(u, v)
    # A successful certified solve proves that H is nonsingular. Thus the
    # edge loads span the balanced loads, including the centered p itself.
    w = H.solve(d)
    T = [[arb(int(i == j)) for j in range(n)] for i in range(n)]
    for e, (i, j) in enumerate(edges):
        T[i][j] = T[j][i] = w[e, 0]
        T[i][i] -= w[e, 0]
        T[j][j] -= w[e, 0]
    # Extra consistency tests. The exact kernel follows from balance above.
    for row in T:
        check((sum(row)-1).contains(0), "row sum")
        check(all(dot(row, col).contains(0) for col in zip(*p)), "equilibrium")
    return T


def inertia(T, anchors):
    # The coordinate columns are an exact kernel. The other coordinate
    # axes complement them because the three omitted rows of P are independent.
    active = [i for i in range(len(T)) if i not in anchors]
    positive = negative = 0
    while active:
        # Midpoints choose the pivot only. All sign decisions use enclosures.
        k = max(active, key=lambda i: abs(float(T[i][i].mid())))
        if T[k][k].contains(0) and len(active) >= 2:
            # A nonsingular indefinite form can have zero diagonal.
            # Replace basis vector e_k by e_k + e_l by congruence.
            k, l = max(combinations(active, 2),
                       key=lambda ij: abs(float(T[ij[0]][ij[1]].mid())))
            T[k][k] = T[k][k] + 2*T[k][l] + T[l][l]
            for j in active:
                if j != k:
                    T[k][j] = T[j][k] = T[k][j] + T[l][j]
        active.remove(k)
        pivot = T[k][k]
        if pivot > 0:
            positive += 1
        elif pivot < 0:
            negative += 1
        else:
            raise ArithmeticError(f"indeterminate pivot {pivot}")
        for pos, i in enumerate(active):
            multiplier = T[i][k] / pivot
            for j in active[pos:]:
                T[i][j] = T[j][i] = T[i][j] - multiplier*T[k][j]
    return positive, 3, negative


def certify(task):
    faces, r, family = task
    ctx.prec = 384
    name = r["identifier"]
    table = r["exact_coordinate_display"]
    check([v["label"] for v in table["vertices"]] == list(range(len(table["vertices"]))), name)
    raw = points(table)
    n = len(raw)
    center = tuple(sum(c)/n for c in zip(*raw))
    p = [diff(x, center) for x in raw]
    triangles, edges = triangulate(faces)
    volumes = [(det(p[i], p[j], p[k]), (i, j, k)) for i, j, k in triangles]
    volume, anchors = max(volumes, key=lambda item: abs(float(item[0].mid())))
    check(not volume.contains(0), name)
    exceptional = any(v.contains(0) for v, _ in volumes)
    if exceptional:
        # Distinguish actual singularities of the centroid polar formula
        # from insufficient precision. Both exceptional tables are quadratic.
        from srp_catalogue_check import exact_points
        x = exact_points(table)
        check(all(sum(col).sign() == 0 for col in zip(*[diff(q, x[0]) for q in x])), name)
        check(all((0 in t) == v.contains(0) for v, t in volumes), name)
    try:
        signature = inertia(equilibrium(p, edges), anchors)
    except ArithmeticError as error:
        raise ArithmeticError(f"{name}: {error}") from error
    # Independent geometric checks. In the weak cases the centroid is
    # also a strict star center, so the ordinary polar fan is available.
    weak, _ = verify_one(r)
    if weak:
        check(all(v > 0 for v, _ in volumes) or all(v < 0 for v, _ in volumes), name)
    return dict(identifier=name, family=family, mirror=r.get("mirror_identifier", ""),
                vertices=n, weak=int(weak), interior=len(r["interior_vertices"]),
                positive=signature[0], zero=signature[1], negative=signature[2],
                centroid_at_vertex=int(exceptional))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=HERE / "signatures.csv")
    args = parser.parse_args()
    folder = ROOT / "output/atlas-1.62"
    raw = (folder / "SRP Atlas.html").read_bytes()
    digest = sha256(raw).hexdigest()
    check(digest == json.loads((folder / "summary.json").read_bytes())["html_sha256"], "Atlas digest")
    print("Atlas SHA-256", digest, flush=True)
    data = json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])
    shapes = data["shapes"] + [s for f in data["infinite_families"] for s in f["members"]]
    tasks = [(s["faces"], r, s.get("family", "")) for s in shapes for r in s["realizations"]]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(certify, tasks, chunksize=4))
    finite = [r for r in rows if not r["family"]]
    members = [r for r in rows if r["family"]]
    check(len(finite) == 1428 and len(members) == 18, "catalogue coverage")
    by_id = {r["identifier"]: r for r in rows}
    check(len(by_id) == len(rows), "duplicate ID")
    for r in finite:
        if r["mirror"]:
            partner = by_id[r["mirror"]]
            check(partner["mirror"] == r["identifier"] and all(
                r[x] == partner[x] for x in ("vertices", "weak", "positive", "zero", "negative")
            ), r["identifier"])
    for group in (finite, members):
        print(len(group), "records, counts by (weak, positive, zero)",
              sorted(Counter((r["weak"], r["positive"], r["zero"]) for r in group).items()))
    print("Centroid vertex", [r["identifier"] for r in rows if r["centroid_at_vertex"]])
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
