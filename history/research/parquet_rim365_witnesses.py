"""Exact controls and horizontal cupola-section closures for the (3,6,5) rim."""
import json
from collections import Counter, defaultdict
from pathlib import Path

from flint import ctx

from parquet_f_cap_witnesses import oriented_faces, sub
from parquet_layer_links import cross, dot, fold_id
from parquet_mixed_chains import REAL
from parquet_rim8_boundary import boundary_chains
from parquet_rim8_control_closures import read_mark
from parquet_rim8_cupola import augmented_parent, octagonal_arcs, seed_facets
from parquet_rim8_fold_walk import exterior_sectors
from parquet_rim8_frames import unit
from parquet_octagon_rim import RimVertex
from parquet_sixty_ncap_witnesses import bevel, certify_case


def cut_cupola(points, faces):
    """Intersect the augmented truncated cube with the lower half of its cupola."""
    above = {i for i, p in enumerate(points) if REAL.gt(p[2], 1)}
    assert len(above) == 4
    kept = {i: j for j, i in enumerate(i for i in range(len(points)) if i not in above)}
    vertices = [points[i] for i in kept]
    crossings = {}
    section_edges = defaultdict(list)
    panels = []
    for ring, word in faces:
        if all(v in above for v in ring):
            assert word == (4,)*4
            continue
        cut_ring, cut_word, section = [], [], []
        for i, (a, b) in enumerate(zip(ring, ring[1:] + ring[:1])):
            if a not in above:
                cut_ring.append(kept[a])
                cut_word.append(word[i])
            if (a in above) == (b in above):
                continue
            key = tuple(sorted((a, b)))
            if key not in crossings:
                assert points[b if a in above else a][2] == 1
                crossings[key] = len(vertices)
                vertices.append(tuple((x+y)/2 for x, y in zip(points[a], points[b])))
            q = crossings[key]
            section.append(q)
            cut_ring.append(q)
            assert word in ((3,)*3, (4,)*4)
            cut_word.append(6 if len(word) == 3 else 4)
        if section:
            a, b = section
            section_edges[a].append(b)
            section_edges[b].append(a)
        panels.append((cut_ring, tuple(cut_word)))
    assert len(section_edges) == 8 and all(len(n) == 2 for n in section_edges.values())
    start = min(section_edges)
    ring = [start, min(section_edges[start])]
    while len(ring) < len(section_edges):
        nxt, = set(section_edges[ring[-1]]) - {ring[-2]}
        assert nxt not in ring
        ring.append(nxt)
    assert start in section_edges[ring[-1]]
    panels.append((ring, (8,)*8))
    return vertices, panels


def mark_assignment(faces, target):
    for seed in seed_facets(faces):
        for reflected in (False, True):
            arcs, intervals, _ = read_mark(faces, seed, reflected)
            if arcs == target:
                words = [intervals[j][1] for j in (0, 5, 10)]
                assert all(word in ((3,)*3, (3,3,6,6)) for word in words)
                return seed, "".join("T" if len(w) == 3 else "Z" for w in words)
    return None


def certified_model(points, faces, mark):
    record = certify_case(8, points, faces)
    degrees = Counter(v for ring, _ in faces for v in ring)
    record.update(marked_face_index=mark[0], strip_assignment=mark[1],
                  vertex_degrees=dict(sorted(Counter(degrees.values()).items())))
    return record


def coordinate_models(arcs=None):
    """Return exact coordinates, facet rings with words, and a seed facet index."""
    if arcs is None:
        arcs = octagonal_arcs()
    target = tuple(arcs[i-1] for i in (3,6,5))
    parent, fs, required, eligible = augmented_parent()
    selected = {frozenset(e) for e in required}
    models = {}
    for extra in [()] + [(edge,) for edge in eligible if frozenset(edge) not in selected]:
        points, faces = bevel(parent, fs, [*required, *extra])
        mark = mark_assignment(faces, target)
        if mark is None or mark[1] in models:
            continue
        assert mark[1] in ("TTT", "TZT")
        models[mark[1]] = (points, faces, mark[0])
        clipped_points, clipped_faces = cut_cupola(points, faces)
        clipped_mark = mark_assignment(clipped_faces, target)
        assert clipped_mark and clipped_mark[1] == "Z" + mark[1][1] + "Z"
        models[clipped_mark[1]] = (clipped_points, clipped_faces, clipped_mark[0])
    assert set(models) == {"TTT","TZT","ZTZ","ZZZ"}
    return models


def geometric_boundary(points, faces, seed):
    """Read both halves of each link and the intervening folds from a full map."""
    faces = oriented_faces(faces)
    included = {seed}
    for _ in range(2):
        vertices = set().union(*(set(faces[i][0]) for i in included))
        included = {i for i, (ring, _) in enumerate(faces) if vertices.intersection(ring)}
    normals, fans = [], defaultdict(dict)
    for i, (ring, labels) in enumerate(faces):
        a,b,c = (points[v] for v in ring[:3])
        normals.append(unit(cross(sub(b,a), sub(c,a))))
        for j,v in enumerate(ring):
            fans[v][ring[j-1]] = i, labels[j], ring[(j+1)%len(ring)]
    disk = [(*faces[i], normals[i], ()) for i in sorted(included)]
    boundary, inner = boundary_chains(disk)

    def fold(i, j):
        return fold_id(-dot(normals[i], normals[j]))

    result = []
    for k, v in enumerate(boundary):
        previous = boundary[k-1]
        around, labels = [], []
        for _ in fans[v]:
            i, a, previous = fans[v][previous]
            around.append(i)
            labels.append(a)
        assert previous == boundary[k-1] and len(set(around)) == len(around)
        split = len(inner[k].labels)
        assert all(i in included for i in around[:split])
        assert all(i not in included for i in around[split:])
        assert tuple(labels[:split]) == inner[k].labels
        assert inner[k].folds == tuple(fold(i,j) for i,j in zip(around, around[1:split]))
        outer = tuple(labels[split:])
        choice = (outer[-1], fold(around[-1], around[0]), outer[0],
                  fold(around[split-1], around[split]), len(outer) == 1)
        result.append((inner[k], choice, outer))
    return tuple(result)


def check_geometric_walk(model, expected_vertices, walks):
    """Match an exact physical boundary and its complete sectors in either orientation."""
    original = geometric_boundary(*model)
    backward = tuple((RimVertex(v.labels[::-1], v.folds[::-1]),
                      (b,y,a,x,same), sectors[::-1])
                     for v,(a,x,b,y,same),sectors in reversed(original))
    for ring in (original, backward):
        for shift in range(len(ring)):
            aligned = ring[shift:] + ring[:shift]
            if tuple(v for v,_,_ in aligned) != tuple(expected_vertices):
                continue
            walk = tuple(c for _,c,_ in aligned)
            if walk in walks and all(s in exterior_sectors(v,c) for v,c,s in aligned):
                return True
    return False


def witnesses(coordinates=None, control_codes=None):
    if coordinates is None:
        coordinates = coordinate_models()
    models = {case: certified_model(p, fs, (seed, case))
              for case, (p,fs,seed) in coordinates.items()}
    for case, data in models.items():
        assert data["vertex_degrees"][4] == (12 if case[0] == "T" else 8)
    assert len({m["unmarked_map_sha256"] for m in models.values()}) == 4
    if control_codes is None:
        previous = Path(__file__).resolve().parents[1]/"output/parquet-rim8-control-closures.json"
        controls = next(r["markings"] for r in json.loads(previous.read_text())["rims"]
                        if r["rim"] == [3,6,5])
        control_codes = {c["code"] for c in controls}
    assert control_codes == {models[c]["unmarked_map_sha256"] for c in ("TTT","TZT")}
    return models


if __name__ == "__main__":
    with ctx.workprec(192):
        print(json.dumps(witnesses(), indent=2))
