"""Construct closures of the octagonal control rims from their sector words.

The inputs are all rims passing the bridge test.  The reference hashes
and their markings are opened only after the reconstruction.  Distances
in the output use layers of complete faces, adjoining all faces meeting
the preceding disk at a vertex or edge.
"""

import json
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

from flint import ctx

from parquet_f_cap_witnesses import oriented_faces
from parquet_rim8_cupola import octagonal_arcs
from parquet_rim8_development import parent_from_rim
from parquet_sixty_ncap_witnesses import bevel, certify_case
from parquet_sixty_six_belts import reverse_arc


OUTPUT = Path(__file__).resolve().parents[1] / "output"


def read_face(face, first, second):
    """Return the cyclic ring and corner labels beginning with first->second."""
    ring, word = face
    start = ring.index(first)
    step, = (d for d in (-1, 1) if ring[(start + d) % len(ring)] == second)
    indices = [(start + d * step) % len(ring) for d in range(len(ring))]
    return tuple(ring[i] for i in indices), tuple(word[i] for i in indices)


def read_mark(faces, seed, reflected=False, *, n=8):
    """Read the three panel arcs and the full oriented face words in all their slots."""
    uses = defaultdict(list)
    for i, (vs, _) in enumerate(faces):
        for a, b in zip(vs, vs[1:] + vs[:1]):
            uses[frozenset((a, b))].append(i)

    def across(face, v, w):
        neighbor, = (i for i in uses[frozenset((v, w))] if i != face)
        return neighbor

    ring, word = faces[seed]
    j = word.index(3)
    ring, _ = read_face(faces[seed], ring[j], ring[(j + (-1 if reflected else 1)) % 5])
    paths, edge_faces, corners = [], [], []
    for i in (0, 2, 4):
        a, b = ring[i], ring[(i + 1) % 5]
        panel = across(seed, a, b)
        arc, word = read_face(faces[panel], b, a)
        assert word == (n,) * n
        path = []
        for j in range(3, n-1):
            v = arc[j]
            w, face = arc[j - 1], panel
            labels, sectors = [], []
            while True:
                face = across(face, v, w)
                if face == panel:
                    assert w == arc[j + 1]
                    break
                local, sector = read_face(faces[face], v, w)
                sectors.append((face, local[-1]))
                labels.append(sector[0])
                w = local[-1]
            path.append(tuple(labels))
            edge_face, following = sectors[-1]
            _, edge_word = read_face(faces[edge_face], v, following)
            edge_faces.append((edge_face, edge_word))
            if len(sectors) == 3:
                corner, following = sectors[1]
                _, corner_word = read_face(faces[corner], v, following)
                corners.append((corner, corner_word))
            else:
                assert len(sectors) == 2
                corners.append(None)
        paths.append(tuple(path))
    paths = tuple(paths)
    segments = []
    for i,path in enumerate(paths):
        segments.extend((a[-1],b[0]) for a,b in zip(path,path[1:]))
        middle = (3,) if i==2 else (6,6)
        segments.append((path[-1][-1], *middle, paths[(i+1)%3][0][0]))
    for segment, (_, edge_word) in zip(segments, edge_faces, strict=True):
        assert edge_word[:len(segment)] == segment
    return paths, edge_faces, corners


def disk_frontiers(faces, seed):
    """Record each actual open boundary cycle in a reconstructed closed map."""
    oriented = oriented_faces(faces)
    all_ids = set(range(len(faces)))
    included = {seed}
    layers = []
    while True:
        uses = {}
        vertices = set()
        for i in sorted(included):
            ring, _ = oriented[i]
            vertices.update(ring)
            for a, b in zip(ring, ring[1:] + ring[:1]):
                if (b, a) in uses:
                    del uses[b, a]
                else:
                    uses[a, b] = i
        if included == all_ids:
            assert not uses
            layers.append({"nfaces": len(included), "boundary": []})
            return layers
        following = {a: b for a, b in uses}
        assert len(following) == len(uses)
        vertex = min(following)
        loop = []
        while not loop or vertex != loop[0]:
            loop.append(vertex)
            vertex = following[vertex]
        assert len(loop) == len(uses)
        row = {"nfaces": len(included), "boundary": loop}
        complement = all_ids - included
        if len(complement) == 1:
            remaining, = complement
            row["closing_face_word"] = read_face(faces[remaining], loop[0], loop[1])[1]
        layers.append(row)
        included.update(i for i, (ring, _) in enumerate(faces) if vertices.intersection(ring))


def templates(points, faces, seed):
    """Find the permissible local bevels by incidence in the recovered parent."""
    edge_faces = defaultdict(list)
    vertex_faces = defaultdict(list)
    for i, (ring, _) in enumerate(faces):
        for v, w in zip(ring, ring[1:] + ring[:1]):
            edge_faces[tuple(sorted((v, w)))].append(i)
            vertex_faces[v].append(i)
    eligible = []
    for edge, pair in edge_faces.items():
        if len(pair) != 2 or any(faces[i][1] != (8,) * 8 for i in pair):
            continue
        ends = [set(vertex_faces[v]).difference(pair) for v in edge]
        if all(len(ids) == 1 and faces[next(iter(ids))][1] == (3, 3, 3) for ids in ends):
            eligible.append(edge)
    touching = [edge for edge in eligible if set(edge).intersection(faces[seed][0])]
    assert len(touching) == 3
    available = [edge for edge in eligible if edge not in touching]
    for cuts in combinations(touching, 2):
        def sectors(edges):
            _, fs = bevel(points, faces, edges)
            arcs, _, _ = read_mark(fs, seed)
            return sum(arcs, ())

        baseline = sectors(cuts)
        changed = {}
        for edge in available:
            alternate = sectors((*cuts, edge))
            changed[edge] = {i: new for i, (old, new) in enumerate(zip(baseline, alternate))
                             if old != new}
        slots = [i for effect in changed.values() for i in effect]
        # Selected remnants have disjoint endpoints. Each observable bevel
        # replaces the two endpoint stars of its unique rim block.
        assert len(slots) == len(set(slots))
        assert all(len(effect) in (0, 2) for effect in changed.values())
        yield cuts, baseline, changed


def solve_bits(target, baseline, changed):
    effects = {j for effect in changed.values() for j in effect}
    if any(target[j] != baseline[j] for j in range(12) if j not in effects):
        return
    selected, free = [], []
    for edge, effect in changed.items():
        if not effect:
            free.append(edge)
        elif all(target[j] == new for j, new in effect.items()):
            selected.append(edge)
        elif any(target[j] != baseline[j] for j in effect):
            return
    for bits in product((False, True), repeat=len(free)):
        yield selected + [e for e, b in zip(free, bits) if b]


def reconstruct(rims, arcs):
    """Fit each input rim to the eligible bevels of its developed parent."""
    models = {}
    rows = []
    for key in sorted(rims):
        paths = tuple(arcs[i - 1] for i in key)
        mirror = tuple(reverse_arc(p) for p in reversed(paths))
        markings = {}
        try:
            points, faces = parent_from_rim(paths)
        except ValueError as exc:
            rows.append({"rim": key, "markings": [], "unit_specialization_failure": str(exc)})
            continue
        seed = 0  # The first face of a developed parent is the restored seed.
        for cuts, baseline, changes in templates(points, faces, seed):
            for reflected, target in enumerate((paths, mirror)):
                for extra in solve_bits(sum(target, ()), baseline, changes):
                    selected = (*cuts, *extra)
                    vs, fs = bevel(points, faces, selected)
                    actual, edge_faces, corner_faces = read_mark(fs, seed, reflected)
                    assert actual == paths
                    cert = certify_case(8, vs, fs)
                    code = cert["unmarked_map_sha256"]
                    models.setdefault(code, {"VEF": cert["VEF"], "rims": set()})["rims"].add(key)
                    # Store one actual witness for each distinct oriented assignment
                    # at this marked rim and closed type.
                    assignment = (tuple(w for _, w in edge_faces),
                                  tuple(s[1] if s else () for s in corner_faces))
                    if (code, assignment) not in markings:
                        marks = disk_frontiers(fs, seed)
                        assert marks[1]["nfaces"] == 6
                        old_faces = {s[0] for s in [*edge_faces, *corner_faces] if s}
                        assert marks[2]["nfaces"] == 6 + len(old_faces)
                        markings[code, assignment] = {
                            "code": code, "parent_selected_edges": selected,
                            "marked_face_index": seed,
                            "reflected": bool(reflected),
                            "interval_faces_and_words": edge_faces,
                            "corner_faces_and_words": corner_faces,
                            "vertex_incidence_layers": marks,
                        }
        marked = list(markings.values())
        rows.append({"rim": key, "markings": marked,
                     "boundaries_after_next_layer": sorted(
                         len(m["vertex_incidence_layers"][3]["boundary"]) for m in marked)})
    return models, rows


def census():
    arcs = octagonal_arcs()
    bridge = json.loads((OUTPUT / "parquet-rim8-incidence.json").read_text())
    rims = [tuple(i + 1 for i in p) for p in bridge["surviving_path_triples"]]
    with ctx.workprec(192):
        models, rows = reconstruct(rims, arcs)
    expected = json.loads((OUTPUT / "parquet-rim8-cupola.json").read_text())["augmented_family"]
    target = {k: {tuple(r) for r in v["rims"]} for k, v in expected["types"].items()}
    assert {k: v["rims"] for k, v in models.items()} == target
    for data in models.values():
        data["rims"] = sorted(data["rims"])
    have = [r for r in rows if r["markings"]]
    depths = Counter(len(m["vertex_incidence_layers"]) - 1 for r in rows for m in r["markings"])
    return {"branch": "unit development of the restored rim, convex hull of its whole faces, then incidence-determined bevels",
            "input_rims": len(rims), "rims_with_closures_in_family": len(have),
            "closed_unmarked_types": len(models), "reference_map_and_rim_sets_match": True,
            "marked_assignment_depth_counts": dict(sorted(depths.items())),
            "models": models, "rims": rows}


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
