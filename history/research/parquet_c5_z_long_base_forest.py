"""Measure long-base trees in the Pass 5 catalogue, using only angular maps.

A child Z has three slots (short base and two interchangeable legs). A
non-Z root keeps its cyclic angle word and all edge slots up to reflection
and rotation. The two members of a reciprocal long-base pair may exchange.
These are rooted tree shapes, before any of the other edge gluings.
"""
import gzip
import json
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path


OUT = Path(__file__).resolve().parents[1] / "output"
INPUT = OUT / "parquet-pass-5-maps.jsonl.gz"
OUTPUT = OUT / "parquet-c5-z-long-base-forest.json"


def measure(faces):
    words = [angles for vertices, angles in faces]
    incident = defaultdict(list)
    for i, (vertices, angles) in enumerate(faces):
        assert len(vertices) == len(angles)
        for j, u in enumerate(vertices):
            v = vertices[(j + 1) % len(vertices)]
            incident[tuple(sorted((u,v)))].append((i,j))
    neighbors = {}
    for a, b in incident.values():
        neighbors[a], neighbors[b] = b, a
    long_edge = {}
    for i, w in enumerate(words):
        if len(w) == 4 and sorted(w) == [3, 3, 6, 6]:
            for j, angle in enumerate(w):
                if angle == w[(j+1) % 4] == 3:
                    long_edge[i] = j
    parents = {i: neighbors[i,j] for i, j in long_edge.items()}
    children = {(p, e): i for i, (p, e) in parents.items()}
    seen = set()

    def slot(face, edge):
        c = children.get((face, edge))
        return branch(c) if c is not None else (".", 0)

    @cache
    def branch(i):
        assert i not in seen, "cycle with a strictly increasing long base"
        seen.add(i)
        j = long_edge[i]
        slots = [slot(i, (j+k) % 4) for k in (2, 1, 3)]
        short, *legs = [name for name, height in slots]
        name = "z" if all(s == "." for s, _ in slots) else (
            "z(" + ",".join((short, *sorted(legs))) + ")"
        )
        return name, 1 + max(height for _, height in slots)

    roots = []
    for i, w in enumerate(words):
        if i in long_edge:
            p, e = parents[i]
            if e == long_edge.get(p) and i < p:
                pair = [branch(i), branch(p)]
                name = "ZZ[" + ",".join(sorted(s for s, _ in pair)) + "]"
                roots.append(("ZZ", name, max(h for _, h in pair) - 1))
            continue
        slots = [slot(i,j) for j in range(len(w))]
        if not any(h for _, h in slots):
            continue
        root = {3:"T", 4:"R", 5:"P"}[w[0]] if len(set(w)) == 1 else "A"
        if root == "A":
            assert len(w) == 4 and all(w[j-1] != w[j] for j in range(4))
        orientations = []
        for d in (1, -1):
            for j in range(len(w)):
                # The edge immediately preceding a corner becomes its
                # following edge when the face orientation is reversed.
                orientations.append(tuple(
                    (w[(j+d*k) % len(w)], slots[(j+d*k-(d==-1)) % len(w)][0])
                    for k in range(len(w))
                ))
        canonical = min(orientations)
        name = root + "[" + ",".join(s for _, s in canonical) + "]"
        roots.append((root, name, max(h for _, h in slots)))
    assert seen == set(long_edge), "unreached directed cycle"
    return roots, len(long_edge)


def census():
    depth_counts = Counter()
    root_counts = Counter()
    shapes = defaultdict(Counter)
    shape_maps = Counter()
    max_size_counts = Counter()
    observed_forests = set()
    depth_witness = {}
    totals = Counter()
    unique_ids = set()
    with gzip.open(INPUT, "rt") as f:
        for line in f:
            item = json.loads(line)
            assert item["id"] not in unique_ids
            unique_ids.add(item["id"])
            roots, nz = measure(item["faces"])
            totals["maps"] += 1
            if not nz:
                totals["z_free_maps"] += 1
                continue
            depth = max(d for _, _, d in roots)
            depth_counts[depth] += 1
            depth_witness.setdefault(depth, item["id"])
            totals["z_maps"] += 1
            totals["z_faces"] += nz
            totals["nontrivial_components"] += len(roots)
            totals["maps_with_paired_root"] += any(r == "ZZ" for r, _, _ in roots)
            for root, name, d in roots:
                root_counts[root] += 1
                shapes[root][name] += 1
            names = tuple(sorted(name for _, name, _ in roots))
            # Lowercase z occurs exactly once in the code of each Z face.
            sizes = [name.count("z") for name in names]
            assert sum(sizes) == nz
            max_size_counts[max(sizes)] += 1
            observed_forests.add(names)
            shape_maps.update(set(names))
    return dict(totals=totals, maximum_depth_by_map=depth_counts,
                largest_component_size_by_map=max_size_counts,
                distinct_nonempty_component_multisets=len(observed_forests),
                depth_witness=depth_witness, component_instances=root_counts,
                different_shapes={r:len(v) for r,v in shapes.items()},
                component_shapes={r:dict(sorted(s.items())) for r,s in shapes.items()},
                maps_containing_shape=dict(sorted(shape_maps.items())))


if __name__ == "__main__":
    report = census()
    OUTPUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    for key in ("totals", "maximum_depth_by_map", "different_shapes", "component_instances"):
        print(key, dict(report[key]))
