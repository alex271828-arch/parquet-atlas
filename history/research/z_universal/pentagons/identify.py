"""Identify observed zero-rectangle quotients by constructing the comparison maps.

Run from the project root with python3 research/z_universal/pentagons/identify.py.
The sole input is cores.json. These comparisons are combinatorial and make no
claim that every possible expansion has been found.
"""
from collections import Counter, defaultdict
import json
from pathlib import Path

WORK = Path("output/z-universal/pentagons")


def cap(start, rim, rotunda):
    """A pentagonal rotunda or a half dodecahedron, with oriented decagon rim."""
    top = [start + i for i in range(5)]
    middle = [v + 5 for v in top]
    faces = [top]
    for i, x in enumerate(top):
        y = top[(i + 1) % 5]
        if rotunda:
            faces += [[y, x, middle[i]],
                      [x, middle[i-1], rim[2*i-1], rim[2*i], middle[i]],
                      [middle[i], rim[2*i], rim[2*i+1]]]
        else:
            faces.append([y, x, rim[2*i], rim[2*i+1], rim[(2*i+2) % 10]])
    return faces


def model(rotunda, shift, elongated=False):
    """Join opposite caps directly, or interpose the twenty-triangle antiprism."""
    north = list(range(20, 30))
    south = list(range(30, 40)) if elongated else north
    faces = cap(0, north, rotunda)
    faces += cap(10, [south[(shift-i) % 10] for i in range(10)], rotunda)
    if elongated:
        for i in range(10):
            j = (i+1) % 10
            faces += [[north[j], north[i], south[i]], [south[i], south[j], north[j]]]
    return [(f, [len(f)]*len(f)) for f in faces]


def augment(faces, base):
    """Replace P by a pentagonal pyramid. Merge each pair of triangles
    across the old boundary to a rhombus, marking both old ends obtuse."""
    apex = 100
    remaining = [f for f, _ in faces if f != base]
    added = []
    for i, y in enumerate(base):
        x = base[i-1]
        other, = [f for f in remaining if x in f and y in f]
        if len(other) == 3:
            remaining.remove(other)
            z, = set(other) - {x, y}
            added.append(([x, z, y, apex], [6, 3, 6, 3]))
        else:
            added.append(([x, y, apex], [3, 3, 3]))
    return [(f, [len(f)]*len(f)) for f in remaining] + added


def canonical(faces):
    """Complete invariant from cyclic vertex stars with labelled corners.
    Number vertices in breadth-first order from each possible directed
    edge and both surface orientations. The multiplicity of the least code
    gives the order of the full automorphism group.
    """
    rot = [defaultdict(dict), defaultdict(dict)]
    for f, w in faces:
        for i, x in enumerate(f):
            a, b = f[i-1], f[(i+1) % len(f)]
            assert a not in rot[0][x] and b not in rot[1][x]
            rot[0][x][a] = (b, w[i])
            rot[1][x][b] = (a, w[i])

    def rooted(r, start, first):
        labels = {start: 0}
        queue = [(start, first)]
        code = []
        for x, y in queue:
            seen = set()
            while y not in seen:
                seen.add(y)
                if y not in labels:
                    labels[y] = len(labels)
                    queue.append((y, x))
                nxt, angle = r[x][y]
                code.extend([labels[y], angle])
                y = nxt
            assert len(seen) == len(r[x])
            code.append(-1)
        assert len(queue) == len(r)
        return tuple(code)

    counts = Counter(rooted(r, x, y) for r in rot for x in r for y in r[x])
    least = min(counts)
    return least, counts[least]


def references():
    candidates = {}
    for name, faces in [
        ("Dodecahedron", model(False, 1)),
        ("J34", model(True, 1)),
        ("Icosidodecahedron", model(True, 0)),
        ("J48", model(True, 0, True)),
    ]:
        code, order = canonical(faces)
        candidates[code] = dict(base=name, operation="none", automorphisms=order)
        for f, _ in faces:
            if len(f) != 5:
                continue
            # The top pentagons of the two rotundas are the axial pair.
            orbit = ("axial" if min(f) in (0, 10) and max(f) < min(f)+5 else "lateral")
            if name not in ("J34", "J48"):
                orbit = "all"
            q = augment(faces, f)
            code, order = canonical(q)
            rec = dict(base=name, operation="augment", orbit=orbit,
                       merged_pairs=sum(len(s) == 4 for s, _ in q), automorphisms=order)
            if name == "Dodecahedron":
                rec["name"] = "J58"
            assert candidates.setdefault(code, rec) == rec
    assert len(candidates) == 10
    return candidates


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for this check.")
    data = json.loads((WORK/"cores.json").read_text())
    ref = references()
    results = {}
    for branch in ("12", "12R", "11", "11R"):
        for row in data[branch]["quotients"]:
            if row["R"]:
                assert row["selected"] == row["selected_high"] == 0
                continue
            key, order = canonical(row["faces"])
            assert order == ref[key]["automorphisms"]
            rec = results.setdefault(key, dict(**ref[key], P=row["P"], selected=0,
                                              selected_high=0, by_source={}))
            assert branch not in rec["by_source"]
            rec["by_source"][branch] = {k: row[k] for k in ("selected", "selected_high")}
            for k in ("selected", "selected_high"):
                rec[k] += row[k]
    totals = {k: sum(rec[k] for rec in results.values()) for k in ("selected", "selected_high")}
    assert totals["selected"] == sum(data[k]["total"] for k in ("11", "11R", "12", "12R"))
    report = dict(totals=totals, identified=list(results.values()),
                  unmatched_reference_maps=[v for k, v in ref.items() if k not in results])
    (WORK/"identification.json").write_text(json.dumps(report, indent=2)+"\n")
    for rec in results.values():
        print(rec["base"], rec.get("orbit", "-"), rec["selected"], rec["selected_high"])
    print(totals)


if __name__ == "__main__":
    main()
