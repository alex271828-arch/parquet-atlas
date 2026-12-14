"""Match every first layer over W with the two heptagon markings of a closed map."""
import json
from collections import Counter

from flint import ctx

from parquet_acute_heptagon_belts import census as belt_census
from parquet_acute_heptagon_fives import FACE, RETIRED, certify as degree_five_census
from parquet_acute_heptagon_geometry import geometry
from parquet_face_domains import FACES, canonical_face
from parquet_k_classification import markings


def census():
    with ctx.workprec(192):
        ordinary = belt_census()
        fives = degree_five_census()
        models = geometry()
    assert FACE == ordinary["seed"] == fives["seed"] == models["seed"]
    assert set(ordinary["excluded_face_words"]) == RETIRED
    assert fives["degree_five_first_rim_survivors"] == 0

    expected = set()
    for row in ordinary["belts"]:
        for layer in row["survivors"]:
            expected.add((row["corner_states"], (layer["edge_words"], layer["corner_words"])))
    assert len(expected) == 5

    witnessed = Counter()
    for model in models["types"]:
        facets = [(p["vertices"], p["angle_labels"]) for p in model["faces"]]
        assert all(canonical_face(w) not in RETIRED for _, w in facets)
        bases = list(markings(facets, FACE))
        assert len(bases) == 2
        hits = [options & expected for options in bases]
        assert len(hits[0]) == 1 and hits[0] == hits[1]
        key, = hits[0]
        witnessed[key] += 1
        belt, (edges, corners) = key
        model["marked_crown_edge_word"] = canonical_face(edges[3])
        model["marked_crown_corner_words"] = [
            canonical_face(w) if w else () for w in (corners[3], corners[4])
        ]
        model["seed_vertex_degrees"] = [len(s) + 1 for s in belt]
    assert witnessed == Counter({key: 1 for key in expected})
    assert len({r["unmarked_map_sha256"] for r in models["types"]}) == len(expected)
    remaining = sorted({canonical_face(w) for w in FACES} - RETIRED - {canonical_face(FACE)})
    return {
        "seed": FACE, "excluded_nonconstant_words": sorted(RETIRED),
        "residual_nonconstant_words_after_this_pass": remaining,
        "all_constant_words_allowed": True,
        "ordinary_angular_belts_by_degree_pattern": ordinary["angular_belts_by_degree_pattern"],
        "acute_joins": ordinary["acute_joins"], "ordinary_belts": ordinary["belts"],
        "degree_five_certificate": fives, "closed_unmarked_types": len(expected),
        **{k: v for k, v in models.items() if k != "seed"},
    }


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
