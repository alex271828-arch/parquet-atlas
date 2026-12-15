"""Check a fresh run, or reconcile the deposited records when no directory is given."""
import argparse
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
from math import lcm
from pathlib import Path

INPUT = Path(__file__).resolve().parent / "input"
sys.path.insert(0, str(INPUT.parent))


def require(ok, context):
    if not ok:
        raise ValueError(f"Check failed at {context}")


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def same_record(record, expected):
    # JSON distinguishes an integer index from a Boolean or a decimal.
    return json.dumps(record, sort_keys=True) == json.dumps(expected, sort_keys=True)


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def key(darts):
    # The original registers hash a tuple of integer triples in the stored order.
    return sha256(repr(tuple(map(tuple, darts))).encode("ascii")).hexdigest()


# Fresh certificates. This section deliberately imports no search code.
def verify_stars(stars):
    # Independent integer calculation on multisets, then restore every order.
    unit = lcm(*range(3, 61))
    angle = {i: unit - 2 * (unit // i) for i in range(3, 61)}
    ordered = set()

    def multisets(left, start=3, word=(), perimeter=0):
        if not left:
            if perimeter > 2 * angle[word[-1]]:
                ordered.update(permutations(word))
            return
        for k in range(start, 61):
            if perimeter + left * angle[k] >= 2 * unit:
                break
            multisets(left - 1, k, word + (k,), perimeter + angle[k])

    for length in (3, 4, 5):
        multisets(length)
    reps = {min(t[i:] + t[:i] for t in (w, w[::-1]) for i in range(len(w))) for w in ordered}
    require(same_record(stars, sorted(reps)), "initial star orbits")
    return ordered


def triangle_code(faces):
    """Check a simplicial sphere and read every flag, without orienting the input."""
    n = len(faces) // 2 + 2
    require(4 <= n <= 12 and len(faces) == 2 * n - 4 and len(set(faces)) == len(faces),
            "triangle count")
    sides = defaultdict(list)
    for f in faces:
        require(len(f) == 3 and all(type(v) is int for v in f)
                and 0 <= f[0] < f[1] < f[2] < n, "triangle indices")
        for a, b, c in permutations(f):
            sides[a, b].append(c)
    require(all(len(pair) == 2 for pair in sides.values()), "edge incidences")
    for v in range(n):
        neighbors = {b for a, b in sides if a == v}
        # A simple 2-regular link on at most five vertices is a single cycle.
        require(3 <= len(neighbors) <= 5, "vertex degree")

    def walk(start):
        queue, index, code = [start], {start: 0}, []
        for a, b, c in queue:
            u, v = sides[a, b]
            nxt, twin = (b, c, a), (b, a, v if c == u else u)
            for flag in (nxt, twin):
                if flag not in index:
                    index[flag] = len(queue)
                    queue.append(flag)
            code.append((3, index[nxt], index[twin]))
        require(len(queue) == 3 * len(faces) and
                len({tuple(sorted(f)) for f in queue}) == len(faces), "connected oriented flags")
        return tuple(code)

    return min(walk(flag) for f in faces for flag in permutations(f))


def verify_coverage(layers):
    tetra = tuple(combinations(range(4), 3))
    require(set(layers[4]) == {triangle_code(tetra)}, "tetrahedral seed")
    for n in range(4, 11):
        expected = set()
        for faces in layers[n].values():
            # Check every possible support for the inverse deletion, including
            # those in a sphere with a negative geometric certificate.
            for size in (1, 2):
                for patch in combinations(faces, size):
                    boundary = set()
                    for f in patch:
                        boundary.symmetric_difference_update(combinations(f, 2))
                    if len(boundary) != size + 2:
                        continue
                    child = set(faces) - set(patch)
                    child.update((a, b, n) for a, b in boundary)
                    if all(sum(v in f for f in child) <= 5 for v in range(n)):
                        expected.add(triangle_code(child))
        require(set(layers[n + 1]) == expected, f"sphere coverage at {n+1} vertices")
    # At twelve vertices the two-ring lemma proves uniqueness.
    require(len(layers[12]) == 1, "five-regular sphere")


def verify_obstruction(faces, row):
    require(set(row) == {"faces", "reason", "tips"}, "obstruction fields")
    rest = set(faces)
    for tip in row["tips"]:
        cap = {f for f in rest if tip in f}
        require(type(tip) is int and len(cap) == 3, "cap tip")
        base = tuple(sorted(set().union(*cap) - {tip}))
        require(len(base) == 3 and base not in rest, "cap base")
        rest = (rest - cap) | {base}
    degrees = sorted(Counter(x for f in rest for x in f).values())
    if row["reason"] == "overfold":
        require(len(row["tips"]) >= 2 and degrees == [3] * 4, "three tetrahedra about an edge")
    else:
        require(row["reason"] == "flat" and row["tips"] and degrees == [4] * 6, "octahedral seam")


def inverse(matrix):
    n = len(matrix)
    rows = [list(map(Fraction, row)) + [Fraction(int(i == j)) for j in range(n)]
            for i, row in enumerate(matrix)]
    for j in range(n):
        k = next((i for i in range(j, n) if rows[i][j]), None)
        require(k is not None, "singular witness")
        rows[j], rows[k] = rows[k], rows[j]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i, row in enumerate(rows):
            if i != j and row[j]:
                rows[i] = [x - row[j] * y for x, y in zip(row, rows[j])]
    return [row[n:] for row in rows]


def verify_unit(faces, row):
    """Existence in a rational cube via a fixed point, plus strict supporting faces."""
    n = len(faces) // 2 + 2
    p, scale = row["center"], row["scale"]
    require(type(scale) is int and scale > 0 and len(p) == n and
            all(len(q) == 3 and all(type(x) is int for x in q) for q in p), "integer witness")
    free = [(v, k) for v in range(n) for k in range(3) if k < v]
    require(all(p[v][k] == 0 for v in range(3) for k in range(v, 3)), "frame")
    edges = sorted({e for f in faces for e in combinations(f, 2)})
    require(len(edges) == len(free), "square edge system")

    def diff(i, j):
        return [a - b for a, b in zip(p[i], p[j])]

    # Work directly in integer coordinates, with target edge length scale.
    residual, jacobian = [], []
    for i, j in edges:
        d = diff(i, j)
        residual.append(sum(x*x for x in d) - scale**2)
        jacobian.append([2 * d[k] * ((v == i) - (v == j)) for v, k in free])
    r = Fraction(scale, 100000)
    for line in inverse(jacobian):
        error = abs(sum(a * b for a, b in zip(line, residual)))
        require(error + 12 * r**2 * sum(map(abs, line)) < r, "unit-edge fixed point")

    span = max(max(axis) - min(axis) for axis in zip(*p))
    margin = 6 * ((span + 2*r)**3 - span**3)
    for i, j, k in faces:
        a, b, c = diff(j, i)
        d, e, f = diff(k, i)
        heights = []
        for v in range(n):
            if v not in (i, j, k):
                x, y, z = diff(v, i)
                heights.append((b*f - c*e)*x + (c*d - a*f)*y + (a*e - b*d)*z)
        require(min(heights) > margin or max(heights) < -margin, "strict support")


def verify_c3(folder, stars):
    require(rows(INPUT / "order.tsv")[-1] ==
            {"pass_id": "28-C3", "seed": "C3", "word": "3 3 3"}, "terminal alphabet")
    ledger = read(folder / "evidence/28-C3/candidates.json")
    layers, finite, outcomes = defaultdict(dict), [], Counter()
    for row in ledger:
        faces = tuple(map(tuple, row["faces"]))
        code = triangle_code(faces)
        layer = layers[len(faces) // 2 + 2]
        require(code not in layer, "duplicate candidate")
        layer[code] = faces
        if "reason" in row:
            verify_obstruction(faces, row)
            outcomes[row["reason"]] += 1
        else:
            require(set(row) in ({"faces", "center", "scale"}, {"faces", "center", "scale", "standard"}),
                    "realization fields")
            verify_unit(faces, row)
            if sorted(Counter(v for f in faces for v in f).values()) == [4] * 6:
                require(same_record(row.get("standard"), ["antiprism", 3]), "triangular antiprism")
                outcomes["standard"] += 1
            else:
                require("standard" not in row, "incorrect standard exclusion")
                finite.append(code)
                outcomes["finite"] += 1
    verify_coverage(layers)
    with gzip.open(folder / "results/28-C3/types.jsonl.gz", "rt", encoding="utf-8") as stream:
        records = [json.loads(line) for line in stream]
    require(same_record(records, [{"id": key(c), "darts": c} for c in sorted(finite)]),
            "finite type stream")
    require(same_record(read(folder / "receipt.json"), {"task": "C3", "stars": len(stars),
            "candidates": len(ledger), "outcomes": dict(outcomes)}), "fresh receipt")
    print(f"C3 only. Checked {len(ledger)} spheres. Rejected {outcomes['overfold']} for excess fold "
          f"and {outcomes['flat']} for flat seams. Excluded {outcomes['standard']} standard. "
          f"Verified {len(finite)} finite types.")


def verify_menu(folder, stars, ordered, *, only_menu=True):
    """Replay the collar census from the common local spherical-link inequalities."""
    # Only the mathematics of a single link is shared with the search.
    from belts import BINS, hinge_rank, fold_table

    words = ["".join(r["word"].split()) for r in rows(INPUT / "order.tsv")[-5:]]
    require(words == ["3366", "55555", "3636", "4444", "333"], "five-word alphabet")
    links = sorted("".join(map(str, w)) for w in ordered if max(w) <= 6)
    spans = {s: hinge_rank(s) for s in links}
    pairs = {w[i-1] + w[i] for w in words for i in range(len(w))}
    successors = defaultdict(list)
    for a in links:
        lo, hi = spans[a[1:] + a[0]]
        for b in links:
            low, high = spans[b]
            if a[1] + b[-1] in pairs and lo <= high and low <= hi:
                successors[a, b[0]].append(b)

    def mirror(s):
        return s[0] + s[:0:-1]

    def central(r):
        return "".join(w[0] for w in r)

    # Enumerate all marked cyclic walks before quotienting the stabilizer.
    def walks(w, r):
        if len(r) == len(w):
            if r[0] in successors[r[-1], w[0]]:
                back = tuple(map(mirror, reversed(r)))
                yield min(t[i:] + t[:i] for t in (r, back) for i in range(len(r))
                          if central(t[i:] + t[:i]) == w)
            return
        for s in successors[r[-1], w[len(r)]]:
            yield from walks(w, r + (s,))

    raw = {r for w in words for s in links if s[0] == w[0] for r in walks(w, (s,))}

    def reducible(r):
        w = central(r)
        return ((w == "55555" and set(r) <= {"566", "5353"})
                or (w == "4444" and set(r) <= {"456", "465"})
                or (w == "3366" and r[2][1] == r[3][-1] == "6"))

    all_cells = (1 << BINS) - 1
    relations = {s: fold_table(s) for s in links}
    domains = {r: [all_cells] * len(r) for r in raw if not reducible(r)}
    trace = {"stars": len(links), "edge_compatible": len(raw), "reduced": len(domains),
             "iterations": []}

    @lru_cache(maxsize=65536)
    def image(s, cells):
        out = 0
        while cells:
            bit = cells & -cells
            cells -= bit
            out |= relations[s][bit.bit_length() - 1]
        return out

    def supported(r, dom, start):
        # Test each cell by one circuit starting at that very edge.
        cells = dom[start]
        good = 0
        while cells:
            x = bit = cells & -cells
            cells -= bit
            for k in range(start, start + len(r)):
                x = image(r[k % len(r)], x) & dom[(k + 1) % len(r)]
                if not x:
                    break
            good |= x & bit
        return good

    while True:
        pool = defaultdict(int)
        for r in list(domains):
            dom = domains[r]
            # Intersecting a domain immediately with its support cannot
            # remove any closed walk through a different edge of this ring.
            for i in sorted(range(len(r)), key=lambda j: dom[j].bit_count()):
                dom[i] = supported(r, dom, i)
                if not dom[i]:
                    del domains[r]
                    break
            else:
                for i, b in enumerate(r):
                    a = r[i-1]
                    pool[a, b] |= dom[i]
                    pool[mirror(b), mirror(a)] |= dom[i]
        trace["iterations"].append(len(domains))
        changed = False
        for r, dom in domains.items():
            for i, b in enumerate(r):
                a = r[i-1]
                keep = dom[i] & pool[b[-1] + b[:-1], a[1:] + a[0]]
                changed |= keep != dom[i]
                dom[i] = keep
        if not changed:
            break

    def priority(r):
        # A label 5 contributes 108 degrees plus the 12-degree charge adjustment.
        charge = sum(360 - sum({"3": 60, "4": 90, "5": 120, "6": 120}[c] for c in w) for w in r)
        return -charge, sum(map(len, r)), r

    trace.update(retained=len(domains), by_face=dict(Counter(map(central, domains))))
    collars = [list(r) for r in sorted(domains, key=priority)]
    cells = [[format(m, "032x") for m in domains[tuple(r)]] for r in collars]
    trace["cell_incidences"] = sum(m.bit_count() for row in domains.values() for m in row)
    require(read(folder / "evidence/five/menu.json.gz") ==
            {"stars": links, "collars": collars, "cells": cells},
            "complete ordered collar list")
    if only_menu:
        require(same_record(read(folder / "receipt.json"), {"task": "five-menu", "stars": len(stars),
                "search_space": trace}), "collar counts")
    print(f"Verified {len(links)} ordered stars and {len(collars):,} five-word collars.", flush=True)
    return collars, trace


def verify_partition(rings, groups):
    """Check coverage by the least collar, independent of the scheduling code."""
    expected = {"prefix", "R-first", "R-middle", "R-high", "R-noZ", "Z", "A", "PT"}
    require(set(groups) == expected, "search families")
    universe = set(range(len(rings)))
    face = ["".join(s[0] for s in ring) for ring in rings]

    def check(name, allowed, before=0, minimum=0, mode="ordinary"):
        job = groups[name]
        ids = job["menu"]
        require(len(ids) == len(allowed) and set(ids) == allowed and
                job["first"] == before < job["end"] <= len(ids) and
                job["minimum_d"] == minimum and job["mode"] == mode, name)
        return set(ids[before:job["end"]])

    prefix = check("prefix", universe)
    rest = universe - prefix
    rect = {i for i in rest if face[i] == "4444"}
    first = check("R-first", rest)
    second = check("R-middle", rest, len(first))
    require(groups["R-first"]["menu"] == groups["R-middle"]["menu"], "common rectangle order")
    other = first | second
    require(other < rect and len(rect - other) == 1, "rectangle partition")
    tip, = rect - other
    require(rings[tip] == ["43333"] * 4, "isolated rectangle")

    def rotates(s, w):
        return len(s) == len(w) and (s in w+w or s[::-1] in w+w)

    isolated = {i for i in rest - other if all("4" not in s or rotates(s, "43333") for s in rings[i])}
    require(check("R-high", isolated, minimum=4, mode="isolated") == {tip}, "high d")
    require(check("R-noZ", {i for i in isolated if face[i] != "3366"}) == {tip}, "no Z")
    for i in isolated:
        for s in rings[i]:
            defect = 360 - sum(180 - 360 // int(k) for k in s)
            require(defect - 12*s.count("5") - 60*(s == "33333") == 30*s.count("4"),
                    "charge identity")

    no_r = {i for i in rest if all("4" not in s for s in rings[i])}
    require(no_r <= isolated, "equality alphabet")
    z = {i for i in no_r if not any(rotates(s, "3356") for s in rings[i])}
    require(check("Z", z) == {i for i in z if face[i] == "3366"}, "Z owners")
    other = {i for i in no_r if face[i] != "3366"}
    require(check("A", other) == {i for i in other if face[i] == "3636"}, "A owners")
    pt = {i for i in other if all("6" not in s for s in rings[i])}
    require(check("PT", pt) == pt and all(face[i] in ("333", "55555") for i in pt), "last owners")
    print(f"Accounted for {len(universe):,} collars under the equality and isolated-rectangle lemmas.")


def verify_fresh(folder, workers=4, replay=False):
    stars = read(folder / "evidence/stars.json")
    ordered = verify_stars(stars)
    print(f"Verified {len(stars)} local stars under the label bound 60.")
    receipt = read(folder / "receipt.json")
    task = receipt["task"]
    require(not replay or task in ("five-bases", "B", "all"), "replay requires a search task")
    if task == "all":
        from reconcile import components, census
        require(receipt["traversal"] in ("fresh","assemble"), "assembly provenance")
        require(receipt["hexagon_search"] in ("fresh","collect"), "hexagon provenance")
        if receipt["traversal"]=="fresh":
            require(receipt["hexagon_search"]=="fresh" and all(
                read(folder/"parts"/tag/"receipt.json")["traversal"]=="fresh"
                for tag in ("B","five-bases")), "fresh components")
        components(folder, workers, verify=True, replay=replay)
        report=census(folder, workers, verify=True, replay=replay)
        expected=dict(task=task,traversal=receipt["traversal"],stars=len(stars),
                      hexagon_search=receipt["hexagon_search"],**report)
        require(same_record(receipt,expected), "full census receipt")
        print("Verified all passes and the separation of standard families.",flush=True)
    elif task == "C3":
        verify_c3(folder, stars)
    elif task == "five-menu":
        verify_menu(folder, stars, ordered)
        print("The menu check covers local collars only.")
    elif task == "B":
        from five import configure
        configure()
        from pass_b import enumerate_pass
        require(receipt["traversal"] in ("fresh", "collect"), "traversal provenance")
        report = enumerate_pass(folder, workers, verify=True, replay=replay)
        expected = dict(task=task, traversal=receipt["traversal"], stars=len(stars), **report)
        require(same_record(receipt, expected), "pass B receipt")
        if replay:
            print("Replayed both seven-word trees, including rejected branches.")
        else:
            print("Checked the emitted maps and ledgers. Use --replay to repeat the seven-word trees.")
    elif task == "five-bases":
        rings, trace = verify_menu(folder, stars, ordered, only_menu=False)
        from five import enumerate_bases
        groups = read(folder / "evidence/five/search/coverage.json")["groups"]
        verify_partition(rings, groups)
        require(receipt["traversal"] in ("fresh", "collect"), "traversal provenance")
        report = enumerate_bases(folder, workers, verify=True, replay=replay)
        expected = dict(task=task, traversal=receipt["traversal"], stars=len(stars), search_space=trace, **report)
        require(same_record(receipt, expected), "five-word receipt")
        if replay:
            print("Replayed all worker trees, including rejected branches.")
        else:
            print("Checked job ledgers and emitted maps. Use --replay to repeat the rejected branches.")
    else:
        raise ValueError("Unsupported task")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", action="store_true", help="also verify evidence digests and B fixed-count arithmetic")
    parser.add_argument("run", type=Path, nargs="?", help="fresh run directory (no deposited records used)")
    parser.add_argument("--workers", type=int, default=4, help="processes for the compiled search and certificates")
    parser.add_argument("--replay", action="store_true", help="rerun the compiled worker trees too")
    args = parser.parse_args()
    if not 1 <= args.workers <= 1024:
        parser.error("choose between 1 and 1024 workers")
    if args.replay and args.run is None:
        parser.error("--replay needs an all, five-bases or B run directory")
    if args.run is not None:
        if args.evidence:
            parser.error("--evidence applies only to the deposited snapshot")
        return verify_fresh(args.run, args.workers, args.replay)
    # Backwards compatibility for the optional deposited-record check.
    # All comparison values and the old checker stay outside the proof tree.
    import subprocess
    snapshot = Path(__file__).resolve().parents[1] / "release/snapshot.py"
    if not snapshot.is_file():
        parser.error("supply a run directory to verify a fresh computation")
    command = [sys.executable, "-I", "-B", str(snapshot)]
    if args.evidence:
        command.append("--evidence")
    raise SystemExit(subprocess.call(command))


if __name__ == "__main__":
    main()
