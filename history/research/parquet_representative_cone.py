"""Exact edge-length parametrizations for realized, corner-labelled convex maps.

Input: a JSON list of {"vertices": [v0,...], "angles": [k0,...]} facets,
a gallery model (parallel "faces" and "words" arrays), or an n=8 census.
Angle label k means pi - 2*pi/k at the corresponding vertex. Vertex IDs
are integers. Face orientations and starting vertices can be chosen separately.

Run with python3.10 and the project's python-flint installation. For example:
  python3.10 research/parquet_representative_cone.py --n8 --all
  python3.10 research/parquet_representative_cone.py --n8 --model b508ffd
  python3.10 research/parquet_representative_cone.py map.json
  python3.10 research/parquet_representative_cone.py map.json --parquet-witness-known

For a single model the free variables are lengths of the listed free edges.
Every length (including dependent lengths) must be positive. For shapes up
to scaling impose sum(lengths)=1. For unmarked shapes identify permutations
from angle-preserving automorphisms. Coordinates follow by the edge walk in a
convex witness. An abstract input's convex realizability is a prerequisite.
For a facet lacking a planar rule the projection rank measures its number of
linear length parameters, scale included. Rank one fixes its shape. Use
--parquet-witness-known only if a parquet realization of every selected map
has been established: then every homothetic copy of that facet is parquet.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
import json
from pathlib import Path

from flint import fmpq

from parquet_face_domains import canonical_face
from parquet_mixed_chains import REAL
from parquet_rim10_realization import echelon, exact_expression, intrinsic_steps
from parquet_side_lengths import closure_matrix, positive_lengths


ROOT = Path(__file__).resolve().parents[1]
HOUSE = (3, 12, 4, 4, 12)
ROOF = (6, 6, 12, 4, 4, 12)
EQUAL_WALL_WORDS = {canonical_face(HOUSE), canonical_face(ROOF)}


@cache
def directions(word):
    """Two exact coordinates per unit edge, in a local basis for the face."""
    if len(set(word)) == 1 or set(word) == {3, 6}:
        return intrinsic_steps(word)
    _, (x, y) = closure_matrix([list(enumerate(word))])
    return tuple(zip(x, y))


def read_models(data, default_name):
    if isinstance(data, dict) and "models" in data:
        return data["models"]
    if isinstance(data, dict):
        for key in ("types", "witnesses", "closures"):
            if isinstance(data.get(key), list):
                data = data[key]
                break
    if isinstance(data, list) and data and "vertices" in data[0] and any(
            field in data[0] for field in ("angles", "angle_labels", "corner_labels")):
        return {default_name: {"facets": data}}
    if isinstance(data, list):
        return {str(i): model for i, model in enumerate(data)}
    if isinstance(data, dict):
        return {default_name: data}
    raise ValueError("expected a JSON facet list, gallery, model or census")


def unpack(model):
    witness = model.get("metric_witness", model.get("independent_metric_witness", model))
    if "words" in witness:
        facets = list(zip(witness["faces"], witness["words"], strict=True))
    else:
        rings = witness.get("facets", witness.get("faces"))
        if not isinstance(rings, list) or not rings:
            raise ValueError("expected a model containing a list of labelled facets")
        facets = []
        for f in rings:
            angles = next((f[key] for key in ("angles", "angle_labels", "corner_labels") if key in f), None)
            if angles is None:
                raise ValueError("expected an angle word on every facet")
            facets.append((f["vertices"], angles))
    return facets, witness


def assemble(facets):
    edge_ids, incidences = {}, Counter()
    face_rows, parquet_rows, unknown = [], [], []
    for f, (ring, word) in enumerate(facets):
        word = tuple(word)
        if (len(ring) < 3 or len(ring) != len(word) or len(set(ring)) != len(ring)
                or any(type(i) is not int for i in ring)
                or any(type(k) is not int or k < 3 for k in word)
                or sum(Fraction(1,k) for k in word) != 1):
            raise ValueError("invalid face cycle or angle word")
        ids = []
        for a, b in zip(ring, ring[1:] + ring[:1]):
            edge = tuple(sorted((a, b)))
            ids.append(edge_ids.setdefault(edge, len(edge_ids)))
            incidences[edge] += 1
        for coords in zip(*directions(word)):
            face_rows.append({i: v for i, v in zip(ids, coords) if v != 0})

        # See parquet_pentagon_structure.tex and parquet_k_prism_sections.tex:
        # the sides adjacent to the floor joining both right corners must match.
        if canonical_face(word) in EQUAL_WALL_WORDS:
            floor = next(j for j, k in enumerate(word) if k == word[(j+1) % len(word)] == 4)
            parquet_rows.append({ids[floor-1]: REAL(1), ids[(floor+1) % len(ids)]: REAL(-1)})
        elif len(set(word)) != 1 and not set(word) <= {3, 6}:
            unknown.append((f, canonical_face(word), ids))
    vertices = {v for edge in edge_ids for v in edge}
    if not incidences or set(incidences.values()) != {2} or len(vertices)-len(edge_ids)+len(facets) != 2:
        raise ValueError("expected a closed sphere map with two faces per edge")
    return list(edge_ids), face_rows, parquet_rows, unknown


def archived_lengths(witness, edges, rows):
    if "lengths_a_plus_b_sqrt2" not in witness:
        return False
    root2 = REAL(2).sqrt()
    lengths = {
        tuple(sorted(edge)): REAL(fmpq(a)) + REAL(fmpq(b))*root2
        for edge, (a,b) in zip(witness["edge_order"], witness["lengths_a_plus_b_sqrt2"], strict=True)
    }
    ordered = [lengths[e] for e in edges]
    if (any(not REAL.gt(x, 0) for x in ordered)
            or any(sum((v*ordered[k] for k,v in row.items()), REAL(0)) != 0 for row in rows)):
        raise ValueError("archived lengths fail exact positivity or closure")
    return True


def projected_facets(pivots, unknown, parquet_witness_known):
    """Rank of restriction of ker M to I equals rank([M; selectors(I)]) minus rank(M)."""
    projections = []
    if unknown:
        one = REAL(1)
        basis = [{j: one, **tail} for j, tail in pivots.items()]
        for f, word, ids in unknown:
            selectors = [{i: one} for i in ids]
            rank = len(echelon(basis + selectors)) - len(pivots)
            projections.append({
                "facet": f,
                "word": word,
                "projection_rank_including_scale": rank,
                "parquet_by_homothety_to_known_witness": parquet_witness_known and rank == 1,
            })
    return projections


def describe(model, details, parquet_witness_known=False):
    facets, witness = unpack(model)
    edges, rows, parquet_rows, unknown = assemble(facets)
    angle_pivots = echelon(rows)
    pivots = echelon([*rows, *parquet_rows]) if parquet_rows else angle_pivots
    checked = archived_lengths(witness, edges, rows+parquet_rows)
    feasible = checked
    if not feasible:
        zero = REAL(0)
        matrix = [[row.get(i, zero) for i in range(len(edges))] for row in rows+parquet_rows]
        positive, _ = positive_lengths(matrix)
        feasible = positive is not None
    dimension = len(edges)-len(pivots)-1 if feasible else None
    if parquet_witness_known and not feasible:
        raise ValueError("the asserted parquet witness contradicts exact positive length feasibility")
    projections = projected_facets(pivots, unknown, parquet_witness_known)
    pending = sorted({p["word"] for p in projections if not p["parquet_by_homothety_to_known_witness"]})
    result = {
        "edges": len(edges),
        "angle_closure_rank": len(angle_pivots),
        "extra_parquet_rank": len(pivots)-len(angle_pivots),
        "known_linear_system_rank": len(pivots),
        "known_linear_system_has_positive_lengths": feasible,
        "dimension_up_to_scale_if_positive": dimension,
        "parquet_witness_asserted": parquet_witness_known,
        "facets_without_a_general_planar_rule": projections,
        "parquet_face_rules_complete": not pending,
        "words_needing_a_metric_parquet_test": pending,
        "archived_positive_lengths_verified": checked,
    }
    if "name" in model:
        result["name"] = model["name"]
    if details:
        # Solve from the greatest pivot index down. A pivot tail may involve
        # later pivots and/or free variables. All coefficients are exact FLINT
        # fexpr strings and each pair [j,c] represents the term c*l[j].
        result.update({
            "edge_order": edges,
            "free_edge_indices": [i for i in range(len(edges)) if i not in pivots],
            "dependent_lengths_in_evaluation_order": [
                {"edge": j, "terms": [[k, exact_expression(-v)] for k,v in sorted(pivots[j].items())]}
                for j in sorted(pivots, reverse=True)
            ],
            "positivity": "Every free and dependent edge length must be strictly positive.",
            "similarity_normalization": "sum of all edge lengths = 1",
            "scope": ("Assumes the labelled map has a convex realization. "
                      "Apply any remaining metric parquet tests to the resulting faces."),
        })
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", nargs="?", type=Path)
    parser.add_argument("--n8", action="store_true", help="use both archived n=8 censuses")
    parser.add_argument("--parquet-witness-known", action="store_true",
                        help="assert that every selected labelled map has a known parquet representative")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--model", help="model ID or a unique prefix; gallery IDs are zero-based indices")
    selection.add_argument("--all", action="store_true", help="summaries for every model plus dimension counts")
    args = parser.parse_args()
    if bool(args.input) == args.n8:
        parser.error("specify one input file or --n8")
    paths = ([ROOT/"output"/f"parquet-rim8-{kind}-closures.json" for kind in ("trivalent","quadrivalent")]
             if args.n8 else [args.input])
    models = {}
    for path in paths:
        incoming = read_models(json.loads(path.read_text()), path.stem)
        if models.keys() & incoming.keys():
            raise ValueError("duplicate model ID across input files")
        models.update(incoming)
    if args.all:
        records = {k: describe(v, details=False, parquet_witness_known=args.parquet_witness_known)
                   for k,v in models.items()}
        histogram = Counter(r["dimension_up_to_scale_if_positive"] for r in records.values()
                            if r["known_linear_system_has_positive_lengths"])
        output = {"count": len(records), "dimension_histogram_if_positive": dict(sorted(histogram.items())),
                  "models": records}
    else:
        if args.model is None:
            if len(models) != 1:
                parser.error("multiple models: use --model ID or --all")
            key = next(iter(models))
        elif args.model in models:
            key = args.model
        else:
            matches = [k for k in models if k.startswith(args.model)]
            if len(matches) != 1:
                parser.error(f"expected one matching model, found {len(matches)}")
            key, = matches
        output = {"model": key, **describe(models[key], details=True, parquet_witness_known=args.parquet_witness_known)}
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
