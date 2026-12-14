"""Exhaust the 36 entirely trivalent rims of the octagonal belt around B."""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from flint import ctx

from parquet_f_cap_witnesses import canonical_map
from parquet_rim8_cupola import octagonal_arcs
from parquet_rim8_quadrivalent_closures import search_rim
from parquet_rim8_quadrivalent_metrics import realize
from parquet_rim8_seed_metrics import seed_metric_limits
from parquet_rim8_trivalent_disks import trivalent_rims
from parquet_rim8_trivalent_models import octagonal_markings, restored_cube_map, witness_catalogue
from parquet_rim8_trivalent_panels import collapsed_panel_orbits, panel_clipping, support_orbit


def census(arcs=None, rim=None, quadrivalent_codes=None):
    if arcs is None:
        arcs = octagonal_arcs()
    rims = trivalent_rims(arcs)
    if rim is not None:
        rim = tuple(rim)
        if rim not in rims:
            raise ValueError("Expected one of the 36 canonical entirely trivalent rims")
        rims = [rim]
    by_map = defaultdict(set)
    by_assignment = {}
    with ctx.workprec(192):
        framed = {}
        rows = [search_rim(r, arcs, framed) for r in rims]
        for row in rows:
            assignments = row.pop("assignments")
            row["assignments_with_closures"] = [a for a in assignments if a["closed_maps"]]
            codes = set()
            for a in row["assignments_with_closures"]:
                by_assignment[row["rim"], a["interval_words"]] = set(a["closed_maps"])
                codes.update(a["closed_maps"])
            for code in codes:
                by_map[code].add(row["rim"])
            row["closed_types"] = sorted(codes)

        # Supply coordinate controls only after the angular enumeration.
        full_codes = {}
        cubes, marks = witness_catalogue(arcs, canonical_codes=full_codes)
        observed_cube = {k:v & cubes.keys() for k,v in by_assignment.items() if v & cubes.keys()}
        assert observed_cube == {k:v for k,v in marks.items() if k[0] in rims}
        models, reconstructed = {}, defaultdict(set)
        for code, facets in sorted(framed.items()):
            metric = realize(facets)
            assert metric["unmarked_map_sha256"] == code
            degrees = Counter(v for ring,_,_,_ in facets for v in ring)
            profile = Counter(degrees.values())
            octagons = sum(w == (8,)*8 for _,w,_,_ in facets)
            assert set(profile) <= {3,4}
            assert profile[4] == 4*(6-octagons)
            axial = [(ring,w) for ring,w,n,_ in facets if sum(x != 0 for x in n) == 1]
            assert len(axial) == 6 and all(w in ((8,)*8,(4,)*4) for _,w in axial)
            rectangular = [r for r,w in axial if len(w) == 4]
            assert len(rectangular) == 6-octagons
            assert {v for r in rectangular for v in r} == {v for v,d in degrees.items() if d == 4}
            faces = [(f["vertices"],tuple(f["angles"])) for f in metric["facets"]]
            markings = list(octagonal_markings(faces, arcs))
            for _, marking, selections in markings:
                if marking in rims:
                    for words in selections:
                        reconstructed[marking, words].add(code)
            if code in cubes:
                assert profile[4] == 0
                assert canonical_map([(r,w) for r,w,_,_ in facets]) == full_codes[code]
            else:
                assert profile[4] > 0
            restored = restored_cube_map(facets)
            parent = sha256(repr(restored).encode()).hexdigest()
            assert restored == full_codes[parent]
            models[code] = {"family":"cube" if code in cubes else "additional",
                            "octagonal_facets":octagons, "vertex_degrees":dict(sorted(profile.items())),
                            "rims":sorted(by_map[code]), "metric_witness":metric,
                            "cube_support_planes":panel_clipping(facets), "restored_cube_type":parent,
                            "faces_certified_for_every_seed_metric":seed_metric_limits(facets),
                            "marked_octagonal_belt_faces":[i for i,_,_ in markings]}
        assert reconstructed == by_assignment
    if quadrivalent_codes is None:
        other = Path(__file__).resolve().parents[1]/"output/parquet-rim8-quadrivalent-closures.json"
        quadrivalent_codes = json.loads(other.read_text())["models"].keys()
    overlap = sorted(quadrivalent_codes & models.keys())
    for row in rows:
        codes = set(row["closed_types"])
        row["cube_types"] = len(codes & cubes.keys())
        row["additional_types"] = len(codes - cubes.keys())
    counts = {key:sum(row[key] for row in rows) for key in
              ("oriented_assignments","assignments_up_to_reflection","surviving_assignments_up_to_reflection")}
    report = {"seed":(3,6,6,6,6), "panel_size":8,
            "scope":"every vertex of the marked angular rim is trivalent; all outer degrees are allowed",
            "type_equivalence":"unmarked facet incidences and cyclic angle labels, including reflections",
            "counts":{"rims":len(rims), **counts,
                      "rim_type_pairs":sum(len(m["rims"]) for m in models.values()),
                      "unmarked_types":len(models), "cube_types":len(models.keys() & cubes.keys()),
                      "additional_types":len(models.keys()-cubes.keys()),
                      "by_octagonal_facet_count":dict(sorted(Counter(m["octagonal_facets"] for m in models.values()).items())),
                      "rims_with_additional_types":sum(bool(row["additional_types"]) for row in rows),
                      "types_also_on_a_quadrivalent_rim":overlap, "unresolved_boundaries":[]},
            "rims":rows, "models":models}
    if rim is None:
        orbit_rows, expected = collapsed_panel_orbits()
        supports = [m["cube_support_planes"] for m in models.values() if m["family"] == "additional"]
        observed = {support_orbit(s["rectangular_coordinate_panels"], s["edge_bevel_normals"])
                    for s in supports}
        assert observed == expected and len(observed) == len(supports)
        report["rectangular_panel_orbits"] = orbit_rows
    return report
