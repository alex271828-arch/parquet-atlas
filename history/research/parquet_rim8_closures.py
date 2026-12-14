"""Test one full outward layer of the octagonal rims around B=(3,6,6,6,6).

An impossible subchain excludes all assignments of the rest of the layer.
For positive witnesses, develop polygons, take an exact checked hull, and
solve for the edge bevels visible at the input rim. The control census is
used only after both the exclusions and the reconstructions.
"""
import json
from collections import Counter

from flint import ctx

from parquet_rim8_control_closures import OUTPUT, reconstruct
from parquet_rim8_cupola import octagonal_arcs
from parquet_rim8_incidence import census as bridge_census
from parquet_rim8_layer_links import assignment_obstruction, checks_by_arc, critical_gaps


def check_marking(arcs, marking):
    """Read the three actual strips out of a map, including shared faces."""
    intervals = [tuple(w) for _, w in marking["interval_faces_and_words"]]
    corners = []
    for corner in marking["corner_faces_and_words"]:
        # The map traversal leaves along the outgoing spoke. The local link
        # routine roots the same corner word along the incoming spoke.
        w = corner[1] if corner else ()
        corners.append(tuple(w[:1]) + tuple(w[:0:-1]))
    assert len(intervals) == len(corners) == 12
    for arc, offset in zip(arcs, (0, 4, 8)):
        assert assignment_obstruction(arc, tuple(intervals[offset:offset+3]),
                                      tuple(corners[offset:offset+4])) is None
    layers = marking["vertex_incidence_layers"]
    assert layers[-1]["boundary"] == []
    next_layer = layers[3]
    return {"map": marking["code"], "boundary_size": len(next_layer["boundary"]),
            "remaining_cap": next_layer.get("closing_face_word", ()),
            "closed_at_layer": len(layers)-1}


def search(paths, rims):
    checks = checks_by_arc(paths)
    forbidden = {i for i, c in checks.items() if c["counts"]["survive"] == 0}
    rejected, candidates = [], []
    for rim in sorted(rims):
        failed = sorted(set(rim) & forbidden)
        if failed:
            rejected.append({"rim": rim, "obstructing_arcs": failed})
        else:
            candidates.append(rim)

    models, rows = reconstruct(candidates, paths)
    recovered, undecided = [], []
    for row in rows:
        rim = row["rim"]
        if row["markings"]:
            arcs = tuple(paths[i-1] for i in rim)
            cases = [check_marking(arcs, m) for m in row["markings"]]
            recovered.append({"rim": rim, "witnesses": cases})
        else:
            # Failure of a particular geometric specialization leaves a rim open.
            undecided.append(rim)
    assert len(rejected) + len(recovered) + len(undecided) == len(rims)
    return checks, rejected, models, recovered, undecided


def census():
    paths = octagonal_arcs()
    bridges = bridge_census(paths)
    rims = [tuple(i+1 for i in r) for r in bridges["surviving_path_triples"]]
    with ctx.workprec(192):
        checks, rejected, models, recovered, undecided = search(paths, rims)
        gaps = critical_gaps(paths)

    reference = json.loads((OUTPUT / "parquet-rim8-cupola.json").read_text())
    expected = {k: set(map(tuple, r["rims"]))
                for k, r in reference["augmented_family"]["types"].items()}
    actual = {k: r["rims"] for k, r in models.items()}
    assert actual == expected
    controls = set().union(*expected.values())
    assert {r["rim"] for r in rejected} == set(rims) - controls
    assert (len(rims), len(rejected), len(controls), len(models), len(undecided)) == (46,20,26,37,0)
    boundaries = Counter(w["boundary_size"] for r in recovered for w in r["witnesses"])
    return {
        "scope": "one full layer of whole facets meeting the preceding patch at a vertex or edge",
        "arc_numbering": "one-based in oriented_free_arc_words of the n=8 census",
        "starting_rims": len(rims),
        "control_rims_recovered": len(controls),
        "distinct_control_types_recovered": len(models),
        "control_types_and_markings_match": True,
        "control_boundary_sizes_after_one_layer": dict(sorted(boundaries.items())),
        "previously_unresolved": {"total": len(rejected), "closures": [], "open_boundaries": [],
                                  "excluded_rims": rejected},
        "arc_checks": checks, "exact_gap_certificates": gaps, "control_rims": recovered,
        "additional_closures_on_control_rims_exhausted": False,
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--rim", type=int, nargs=3, metavar=("A","M","C"),
                       help="exhaust the closures of a single canonical realized angular rim")
    modes.add_argument("--all-quadrivalent", action="store_true",
                       help="exhaust and compare all closures across the 26 surviving quadrivalent rims")
    modes.add_argument("--all-trivalent", action="store_true",
                       help="exhaust and compare all closures across the 36 entirely trivalent rims")
    args = parser.parse_args()
    if args.rim == [3,6,5]:
        from parquet_rim365_closures import census as complete_rim
        report = complete_rim()
    elif args.all_trivalent or (args.rim and all(i in (6,7,9,10) for i in args.rim)):
        from parquet_rim8_trivalent_closures import census as complete_trivalent
        report = complete_trivalent(rim=args.rim)
    elif args.all_quadrivalent or args.rim is not None:
        from parquet_rim8_quadrivalent_closures import census as complete_quadrivalent
        try:
            report = complete_quadrivalent(rim=args.rim)
        except ValueError as error:
            parser.error(str(error))
    else:
        report = census()
    print(json.dumps(report, indent=2))
