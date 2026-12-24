"""Verify the trivial full symmetry groups in the finite Atlas.

Run with the Sequence dependencies. The mirror correspondence is checked by
srp_catalogue_check.py. A fixed point of reflection is already known to
have an improper symmetry. Test all map automorphisms on one representative
of each chiral pair. Numerical symmetry annotations are used only for comparison.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from hashlib import sha256
import json

from srp_catalogue_check import geometry
from srp_plan_checks import ROOT, check, ctx, diff, dot, inside, points
from srp_piece_match import _map_orders
from volume_simplify import _field, _constant_keys, _evaluate_volume
from srp.coordinates.arithmetic import symbols_for
import sympy as sp


def shapes():
    folder = ROOT / "output/atlas-1.62"
    raw = (folder / "SRP Atlas.html").read_bytes()
    check(sha256(raw).hexdigest() == json.loads((folder / "summary.json").read_bytes())["html_sha256"],
          "Atlas digest")
    return json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])["shapes"]


def automorphisms(faces):
    _, orders = _map_orders(tuple(map(tuple, faces)))
    root = orders[0]
    inverse = [root.index(i) for i in range(len(root))]
    return [tuple(order[j] for j in inverse) for order in orders[1:]]


def survivors(table, p, permutations):
    pairs = list(combinations(range(len(p)), 2))

    @lru_cache(None)
    def distance(i, j):
        v = diff(p[i], p[j])
        return dot(v, v)

    possible = [g for g in permutations
                if all(distance(i, j).overlaps(distance(g[i], g[j])) for i, j in pairs)]
    if not possible:
        return []
    # Overlapping intervals require an exact equality test.
    f, values = _field(_constant_keys(table))
    symbols = symbols_for(table)

    @lru_cache(None)
    def scalar(s):
        return _evaluate_volume(sp.sympify(s, locals=symbols), values, f)

    q = [tuple(map(scalar, row["coordinates"])) for row in table["vertices"]]

    @lru_cache(None)
    def exact(i, j):
        x, y, z = diff(q[i], q[j])
        return (x*x + y*y + z*z) % f

    return [g for g in possible if all(exact(i, j) == exact(g[i], g[j]) for i, j in pairs)]


def main():
    ctx.prec = 384
    asymmetric = {}
    convex = []
    counts = Counter()
    for shape in shapes():
        perms = automorphisms(shape["faces"])
        for r in shape["realizations"]:
            tag = r["identifier"]
            mirror = r.get("mirror_identifier")
            if not mirror or r["number"] > int(mirror.rsplit(".", 1)[1]):
                continue
            table = r["exact_coordinate_display"]
            p = points(table)
            group = survivors(table, p, perms)
            order = 1 + len(group)
            counts[order] += 1
            check(order == r["symmetry"]["order"], tag)
            if tag == "4.[29].1":
                check(order == 2 and len(perms) == 1, tag)
            if tag == "4.[29].3":
                check(order == 1 and len(perms) == 1 and perms[0][0] == 9, tag)
                check(inside(p, 0, r["hull_triangles"]), tag)
                v = tuple(round(x*10**8) for x in r["weak_convexity"]["separating_normals"][9])
                check(all(dot(v, p[9]) > dot(v, q) for i, q in enumerate(p) if i != 9), tag)
            if order == 1:
                asymmetric[tag] = (shape["map_id"], len(p), len(perms) + 1)
                if geometry(shape["faces"], r, p) < 2:
                    convex.append((tag, len(r["coplanar_edges"])))
    check(sum(counts.values()) == 252, "chiral pairs")
    maps = {m: a for m, _, a in asymmetric.values()}
    smallest = min(n for _, n, _ in asymmetric.values())
    print("Chiral pairs by group order", sorted(counts.items()))
    print("Trivial groups", len(asymmetric), "on", len(maps), "maps")
    print("Map automorphism orders", Counter(a for _, _, a in asymmetric.values()))
    print("Fewest vertices", smallest, [i for i, (_, n, _) in asymmetric.items() if n == smallest])
    print("Convex, with seam counts", convex)
    print("Asymmetric full classes on 5.[103]", sum(m == "5.[103]" for m, _, _ in asymmetric.values()))


if __name__ == "__main__":
    main()
