"""Classify closed PP on the surviving quadrivalent octagon rims around B."""
from collections import Counter, defaultdict

from flint import ctx

from parquet_f_cap_witnesses import canonical_map
from parquet_rim8_cupola import octagonal_arcs
from parquet_rim8_incidence import census as bridge_census
from parquet_rim8_layer_links import checks_by_arc
from parquet_rim8_quadrivalent_disks import disk_candidates, reflection_word_key
from parquet_rim8_quadrivalent_metrics import realize
from parquet_rim8_quadrivalent_models import witness_catalogue
from parquet_rim8_quadrivalent_walks import close_disk


CONTROL = (3, 6, 5)


def quadrivalent_rims(arcs):
    bridge = bridge_census(arcs)
    excluded = {j for j, row in checks_by_arc(arcs).items() if row["counts"]["survive"] == 0}
    rims = [tuple(i+1 for i in triple) for triple in bridge["surviving_path_triples"]]
    return sorted(rim for rim in rims if excluded.isdisjoint(rim))


def search_rim(rim, arcs, framed_maps):
    paths = tuple(arcs[i-1] for i in rim)
    assignments, reflection_orbits, surviving_orbits = [], set(), set()
    depths = defaultdict(Counter)
    for words, disk in disk_candidates(rim, arcs):
        result = close_disk(disk, closed_maps=framed_maps)
        key = reflection_word_key(paths, words)
        reflection_orbits.add(key)
        if result["unresolved_boundaries"]:
            raise ValueError((rim, words, result["unresolved_boundaries"]))
        for level in result["layers"]:
            depth = level["depth"]
            depths[depth]["disks"] += 1
            depths[depth].update({k:v for k,v in level.items() if k not in ("depth","boundary_edges")})
        if result["closed_maps"]:
            surviving_orbits.add(key)
        assignments.append({"interval_words":words, **result})
    return {"rim":rim, "oriented_assignments":len(assignments),
            "assignments_up_to_reflection":len(reflection_orbits),
            "surviving_assignments_up_to_reflection":len(surviving_orbits),
            "saturation_steps":dict(sorted(depths.items())), "assignments":assignments}


def scope_counts(rows, models):
    by_rim = {tuple(row["rim"]): {c for a in row["assignments"] for c in a["closed_maps"]}
              for row in rows}
    incidence = Counter(c for codes in by_rim.values() for c in codes)
    totals = Counter()
    for row in rows:
        for key in ("oriented_assignments","assignments_up_to_reflection","surviving_assignments_up_to_reflection"):
            totals[key] += row[key]
    return {"rims":len(rows), **totals, "rim_type_pairs":sum(incidence.values()),
            "unmarked_types":len(incidence),
            "by_family":dict(sorted(Counter(models[c]["family"] for c in incidence).items())),
            "unmarked_types_by_number_of_rims":dict(sorted(Counter(incidence.values()).items())),
            "rim_type_pairs_by_closing_step":dict(sorted(
                (depth, sum(row["saturation_steps"].get(depth, {}).get("closed",0) for row in rows))
                for depth in {d for row in rows for d in row["saturation_steps"]})),
            "unresolved_boundaries":[]}


def census(arcs=None, rim=None):
    if arcs is None:
        arcs = octagonal_arcs()
    with ctx.workprec(192):
        rims = quadrivalent_rims(arcs)
        assert len(rims) == 26 and CONTROL in rims
        if rim is not None:
            rim = tuple(rim)
            if rim not in rims:
                raise ValueError("Expected one of the 26 canonical quadrivalent rims")
            rims = [rim]
        framed_maps = {}
        rows = [search_rim(r, arcs, framed_maps) for r in rims]

        # Only now introduce the coordinate construction. Compare all markings
        # with the full twelve-word assignment that produced each closure.
        canonical_codes = {}
        witnesses, expected = witness_catalogue(arcs, canonical_codes=canonical_codes)
        actual = {}
        for row in rows:
            closed = set()
            for a in row["assignments"]:
                if a["closed_maps"]:
                    actual[row["rim"], a["interval_words"]] = set(a["closed_maps"])
                    closed.update(a["closed_maps"])
            row["closed_types"] = sorted(closed)
            assert len(closed) == 4
        assert actual == {key:codes for key,codes in expected.items() if key[0] in rims}
        models = {}
        for code, facets in sorted(framed_maps.items()):
            assert canonical_codes[code] == canonical_map([(r,w) for r,w,_,_ in facets])
            metric = realize(facets)
            assert metric["unmarked_map_sha256"] == code
            assert metric["VEF"] == witnesses[code]["VEF"]
            models[code] = {**witnesses[code], "independent_metric_witness":metric}

    report = {"seed":(3,6,6,6,6), "panel_size":8,
              "scope":"at least one quadrivalent vertex on the marked octagonal rim",
              "type_equivalence":"unmarked facet incidence and cyclic angle labels, including reflection",
              "saturation_step_1":"adjoin every whole facet meeting the disk of the twelve interval words",
              "all_tested_rims":scope_counts(rows, models), "rims":rows, "models":models}
    if rim is None:
        other = [row for row in rows if row["rim"] != CONTROL]
        report["excluding_control_rim_365"] = scope_counts(other, models)
        assert report["all_tested_rims"]["by_family"] == {"uncut":37, "cut":37}
        assert report["excluding_control_rim_365"]["by_family"] == {"uncut":35, "cut":35}
    return report
