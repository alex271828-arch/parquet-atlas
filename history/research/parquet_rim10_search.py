"""Grow convex parquet maps one whole facet at a time above a decagonal rim."""
import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from flint import ctx

from parquet_rim10_search_disks import RIM, rim_cases
from parquet_rim10_search_topology import Invalid, Surface, encode, map_code


def digest(code):
    """The comparison uses complete tuples. The report stores their fingerprints."""
    return sha256(repr(code).encode("ascii")).hexdigest()


def search(disk, reverse_priority=False, node_limit=None, *, on_closed=None, on_unresolved=None):
    """Return closed marked maps and an explicit record of every unfinished branch."""
    stats = Counter()
    rejected = Counter()
    marked = {}
    unresolved = []

    def record_open(facets, record):
        if on_unresolved is not None:
            on_unresolved(facets, record)
        unresolved.append(record)

    def visit(facets, trace):
        if node_limit is not None and stats["nodes"] >= node_limit:
            record_open(facets, {"reason":"node limit", "trace":trace, "faces":len(facets)})
            return
        stats["nodes"] += 1
        stats["max_steps_from_first_layer"] = max(stats["max_steps_from_first_layer"], len(trace))
        try:
            skin = Surface(facets)
        except Invalid as exc:
            rejected[str(exc)] += 1
            return
        if not skin.starts:
            if len(skin.rays) - len(skin.halfedges)//2 + len(facets) != 2:
                rejected["Euler characteristic"] += 1
                return
            if on_closed is None:
                faces = [(f.ring, f.word) for f in facets]
                code = map_code(faces)
                if code not in marked:
                    marked[code] = map_code(faces, seed=None)
            else:
                on_closed(facets)
            stats["closed_leaves"] += 1
            return

        pivot, choices = None, None
        edges = reversed(skin.starts) if reverse_priority else iter(skin.starts)
        for edge in edges:
            options = skin.options(edge)
            if options is None:
                continue
            if not options:
                rejected["empty edge menu"] += 1
                return
            if choices is None or len(options) < len(choices):
                pivot, choices = edge, options

        if pivot is None:
            record_open(facets, {"reason": "undetermined boundary folds", "trace": trace,
                                 "faces": len(facets), "boundary_edges": len(skin.starts)})
            return
        stats["forced_steps" if len(choices) == 1 else "branching_steps"] += 1
        for i, choice in enumerate(choices):
            visit(skin.advance(pivot, choice), trace + ((pivot, i),))

    visit(encode(disk), ())
    return marked, {"search": dict(stats), "rejections": dict(sorted(rejected.items())),
                    "unresolved_boundaries": unresolved}


def census(rim=RIM, strip_filter=None, verify_order=False, node_limit=None):
    if node_limit is not None and node_limit < 1:
        raise ValueError("The node limit must be positive")
    rows, generated = [], []
    with ctx.workprec(192):
        for (strips, bridges), disk in rim_cases(rim):
            if strip_filter is not None and strips != strip_filter:
                continue
            marked, row = search(disk, node_limit=node_limit)
            row.update(strip_assignments=strips, bridge_words=bridges, starting_facets=len(disk))
            if verify_order:
                repeated, audit = search(disk, reverse_priority=True, node_limit=node_limit)
                row["reverse_edge_order"] = dict(audit, same_closed_maps=(marked == repeated))
                if not audit["unresolved_boundaries"] and not row["unresolved_boundaries"]:
                    assert marked == repeated
            row["closed_marked_to_unmarked"] = {digest(k):digest(v) for k,v in sorted(marked.items())}
            rows.append(row)
            generated.append(marked)
    if not rows:
        raise ValueError("The requested strip triple does not occur on this rim")

    # Only after growing all requested branches introduce the geometric comparison.
    controls = None
    if rim == RIM:
        from parquet_rim10_search_controls import control_maps
        controls = control_maps(marked_codes=True)
    union = {}
    for row, found in zip(rows, generated, strict=True):
        row["marked_maps"] = len(found)
        row["unmarked_maps"] = len(set(found.values()))
        if controls is not None:
            expected = controls[row["strip_assignments"]]
            row["missing_controls"] = sorted(map(digest, expected.keys() - found.keys()))
            row["additional_angular_candidates"] = sorted(map(digest, found.keys() - expected.keys()))
            assert all(expected[k] == found[k] for k in expected.keys() & found.keys())
        for key, value in found.items():
            previous = union.setdefault(key,value)
            assert previous == value

    verified = controls is not None and all(not r["missing_controls"] and
                                             not r["additional_angular_candidates"] for r in rows)
    unresolved = sum(len(r["unresolved_boundaries"]) for r in rows)
    report = {"rim": rim, "scope": "all first layers" if strip_filter is None else "selected first layer",
            "first_layers": len(rows), "nodes": sum(r["search"]["nodes"] for r in rows),
            "closed_leaves": sum(r["search"].get("closed_leaves",0) for r in rows),
            "marked_maps": len(union), "unmarked_maps": len(set(union.values())),
            "unresolved_boundaries": unresolved, "compared_with_geometric_controls": controls is not None,
            "all_closed_maps_match_realized_controls": verified,
            "exhaustive_realized_result_for_selected_layers": verified and unresolved == 0,
            "assignments": rows}
    if node_limit is not None:
        report["node_limit_per_starting_disk"] = node_limit
    if strip_filter is None:
        families = Path(__file__).resolve().parents[1] / "output/parquet-rim10-families.json"
        family_rows = json.loads(families.read_text())["per_rim"]["rims"]
        realized = next(r["all_family_marked_types"] for r in family_rows if tuple(r["rim"]) == rim)
        # Every realized family member is among the candidates of a finished
        # angular search. Equal cardinalities then certify the entire set.
        report["realized_family_marked_lower_bound"] = realized
        if unresolved == 0:
            assert len(union) >= realized, "Angular search missed known marked types"
            report["exhaustive_realized_result_for_selected_layers"] = verified or len(union) == realized
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rim", nargs=3, type=int, default=RIM, metavar=("A","M","C"),
                        help="canonical arc IDs (default: 17 17 17)")
    parser.add_argument("--strips", nargs=3, type=int, metavar=("I","J","K"),
                        help="restrict to these three first-layer strip assignments")
    parser.add_argument("--verify-order", action="store_true",
                        help="repeat the angular search with the opposite priority among tied edges")
    parser.add_argument("--output", type=Path, help="write the census to a JSON file")
    parser.add_argument("--node-limit", type=int, help="nodes per starting disk and traversal; record all unexplored branches")
    args = parser.parse_args()
    result = census(tuple(args.rim), tuple(args.strips) if args.strips else None, args.verify_order, args.node_limit)
    report = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")
