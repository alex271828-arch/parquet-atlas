"""Exact cut and uncut cupola models with every marked B face read in both senses."""
import json
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

from flint import ctx

from parquet_f_cap_witnesses import canonical_map
from parquet_rim365_witnesses import cut_cupola
from parquet_rim8_control_closures import read_mark
from parquet_rim8_cupola import augmented_parent, octagonal_arcs, seed_facets
from parquet_rim8_frames import vector_id
from parquet_sixty_ncap_witnesses import bevel, certify_case


def eligible_orbits(points, faces, edges):
    """Group the edge sets leaving a B by actual horizontal square symmetries."""
    ids = {vector_id(p): i for i, p in enumerate(points)}
    edges = tuple(tuple(sorted(e)) for e in edges)
    permutations = set()
    for swap, sign_x, sign_y in product((False, True), (-1, 1), (-1, 1)):
        image = []
        for x, y, z in points:
            if swap:
                x, y = y, x
            image.append(ids[vector_id((sign_x*x, sign_y*y, z))])
        permutations.add(tuple(edges.index(tuple(sorted((image[u], image[v])))) for u,v in edges))
    assert len(permutations) == 8
    triangles = [set(r) for r,w in faces if w == (3,3,3)]
    counts = Counter()
    for size in range(2, len(edges) + 1):
        for selected in combinations(range(len(edges)), size):
            endpoints = {v for i in selected for v in edges[i]}
            if any(len(endpoints & t) == 2 for t in triangles):
                representative = min(tuple(sorted(p[i] for i in selected)) for p in permutations)
                counts[representative] += 1
    assert sum(counts.values()) == 209 and len(counts) == 37
    return [(tuple(edges[i] for i in selected), n) for selected, n in sorted(counts.items())]


def witness_catalogue(arcs=None, *, canonical_codes=None):
    """Return JSON-safe model records and an assignment-indexed set of full map codes.

    The assignment key contains a canonical one-based rim and its twelve whole
    oriented interval words. The corner-only words on these rims are rectangles.
    Supply a dictionary as canonical_codes to retain the complete canonical
    map of every coordinate witness for exact comparison with the abstract walk.
    """
    if arcs is None:
        arcs = octagonal_arcs()
    parent, panels, _, eligible = augmented_parent()
    orbit_reps = eligible_orbits(parent, panels, eligible)
    models, by_assignment = {}, defaultdict(set)
    for edges, orbit_size in orbit_reps:
        uncut = bevel(parent, panels, edges)
        previous = None
        for family, (points, faces) in (("uncut", uncut), ("cut", cut_cupola(*uncut))):
            cert = certify_case(8, points, faces)
            code = cert["unmarked_map_sha256"]
            assert code not in models
            if canonical_codes is not None:
                full_code = canonical_map(faces)
                assert canonical_codes.setdefault(code, full_code) == full_code
            degrees = Counter(v for ring, _ in faces for v in ring)
            profile = Counter(degrees.values())
            assert set(profile) == {3, 4} and profile[4] == (12 if family == "uncut" else 8)
            rims = set()
            for seed in seed_facets(faces):
                views = [read_mark(faces, seed, reflected) for reflected in (False, True)]
                canonical = min(view[0] for view in views)
                rim = tuple(arcs.index(p)+1 for p in canonical)
                rims.add(rim)
                for paths, intervals, corners in views:
                    if paths == canonical:
                        assert all(c is None or c[1] == (4,)*4 for c in corners)
                        by_assignment[rim, tuple(w for _, w in intervals)].add(code)
            assert rims
            models[code] = {
                "family": family, "VEF": cert["VEF"], "vertex_degrees": dict(sorted(profile.items())),
                "selected_edges": edges, "indexed_subsets_in_orbit": orbit_size,
                "rims": sorted(rims), "marked_seed_facets": seed_facets(faces),
            }
            if previous is not None:
                assert models[previous]["rims"] == sorted(rims)
                models[code]["uncut_partner"] = previous
                models[previous]["cut_partner"] = code
            previous = code
    reference = Path(__file__).resolve().parents[1]/"output/parquet-rim8-cupola.json"
    known = json.loads(reference.read_text())["augmented_family"]["types"]
    computed = {c: r for c, r in models.items() if r["family"] == "uncut"}
    assert set(known) == set(computed)
    assert all(computed[c]["rims"] == sorted(map(tuple, known[c]["rims"])) for c in computed)
    return models, dict(by_assignment)


if __name__ == "__main__":
    with ctx.workprec(192):
        models, assignments = witness_catalogue()
    rims = sorted({r for r, w in assignments})
    print(json.dumps({"unmarked_types": len(models), "models": models,
                      "rims": [{"rim": r, "assignments": [
                          {"words": w, "codes": sorted(codes)}
                          for (q,w), codes in assignments.items() if q == r]} for r in rims]}, indent=2))
