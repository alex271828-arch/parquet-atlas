"""Compare zero-hinge Pass 5 results with the historical Swift catalogue.

With no positional arguments check all 80 expected files. For a spot check,
pass one or more result JSON paths. The historical index gives 79 decisions.
Atlas 1.61 preserves the exact coordinates for their 475 positive classes.
The unmatched map receives a local consistency check only. This comparison
does not replay the original searches or prove completeness.
"""
import argparse
from collections import Counter
import csv
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUTPUT = HERE.parents[1] / "output"
sys.path.insert(0, str(HERE.parent / "swift-one-experimental"))
from compare_one import Metrics, ctx, read, require, runtime, validate_orbits
from compare_runs import Tables


def zero_hinges(faces):
    """Peel the original edges, excluding all face diagonals."""
    adj = {v: set() for f in faces for v in f}
    for f in faces:
        for i, v in enumerate(f):
            adj[v].add(f[i-1])
            adj[f[i-1]].add(v)
    todo = [v for v in adj if len(adj[v]) < 4]
    while todo:
        v = todo.pop()
        for w in adj.pop(v):
            adj[w].remove(v)
            if len(adj[w]) == 3:
                todo.append(w)
    return not adj


def catalogue():
    """Join by hashed labeled cycles, using the Pass 5 crosswalk for PDE IDs."""
    with (OUTPUT / "srp-proof-review/pass5.csv").open() as file:
        crosswalk = {r["candidate_id"]: r for r in csv.DictReader(file) if r["fde"]}
    archive = read(OUTPUT / "swift-pde-catalogue-check.json")
    indexed = {r["PDE"]: r for r in archive["cases"]}
    atlas = (OUTPUT / "atlas-1.61/SRP Atlas.html").read_text(encoding="utf-8")
    marker = '<script type="application/json" id="srp-atlas-data">'
    data = json.loads(atlas.split(marker, 1)[1].split("</script>", 1)[0])
    require(data["version"] == "1.61", "wrong reference Atlas edition")
    positive = {s["candidate_id"]: s for s in data["shapes"]}
    records = {}
    with (OUTPUT / "universal-filters-1.1/pass-05/5FDE.jsonl").open() as file:
        for i, item in enumerate(map(json.loads, file), 1):
            if not zero_hinges(item["faces"]):
                continue
            case = item["5FDE"]
            cid = sha256(repr((-1, tuple(map(tuple, item["faces"])))).encode("ascii")).hexdigest()
            require(cid == item["candidate_id"], f"{case}: inconsistent candidate ID")
            link = crosswalk[cid]
            require(link["fde"] == case == f"5FDE{i}", f"{case}: wrong crosswalk entry")
            old = indexed[link["pde"]] if link["pde"] else None
            shape = positive.get(cid)
            if old is None:
                require(case == "5FDE1558" and shape is None, "unexpected unpaired map")
            else:
                require(old["status"] == link["swift"] in ("complete", "empty"),
                        f"{case}: missing completed historical record")
                require((old["status"] == "complete") == bool(shape),
                        f"{case}: historical decision disagrees with Atlas")
                if shape:
                    require(shape["source_candidate"] == old["PDE"] and shape["P"] == old["P"]
                            and shape["source_engine"] == "Swift" and shape["search_complete"]
                            and shape["faces"] == item["faces"],
                            f"{case}: mismatched historical coordinate source")
                count = len(shape["realizations"]) if shape else 0
                require(old["accepted_count"] == count, f"{case}: historical count differs")
            records[case] = item, old, shape
    require(len(records) == 80 and sum(r is not None for _, r, _ in records.values()) == 79
            and sum(bool(s) for _, _, s in records.values()) == 74
            and sum(r["accepted_count"] for _, r, _ in records.values() if r) == 475,
            "unexpected size of historical Pass 5 comparison")
    return records


@lru_cache(None)
def atlas_scalar(text):
    # Atlas has already applied its mirror transform, writing unary minus
    # around a FLINT indexed polynomial root. Decode no other expression.
    if text.startswith("(- ") and text.endswith(")"):
        return (-runtime.parse(text[3:-1])).text()
    return text


def legacy_pose(row, labels):
    coords = [[atlas_scalar(x) for x in p] for p in row["coordinates_exact"]]
    inside = row["interior_vertices"]
    return dict(vertex_order=labels, coordinates_exact=coords, chiral=row["orbit"]["chiral"],
                interior_vertices=len(inside), interior_labels=inside)


def compare(result, record, *, recheck_interiors=False):
    item, old, shape = record
    metrics = (Metrics if recheck_interiors else Tables)(item["faces"])
    require(result["case"] == item["5FDE"] and result["candidate_id"] == item["candidate_id"]
            and result["faces"] == metrics.faces, "changed case, candidate ID or labeled face cycles")
    require(result["k"] == 0 and result["unit_edge_length"] == 1
            and result["global_search_complete"] is True, "incomplete or wrong-scope result")
    rows = result["realizations"]
    require(result["status"] == ("COMPLETE" if rows else "EMPTY")
            and result["proper_count"] == len(rows), "inconsistent result or count")
    require(len({p["id"] for p in rows}) == len(rows), "duplicate realization ID")
    counts = [p["interior_vertices"] for p in rows]
    require(counts == sorted(counts), "incorrect interior ordering")
    def indexed(poses):
        orbits = [metrics.key(p, new=True) for p in poses]
        validate_orbits(orbits)
        return dict(zip(orbits, (p["interior_vertices"] for p in poses)))

    keys = indexed(rows)
    info = dict(case=item["5FDE"], proper_count=len(keys),
                metric_orbits=len({m for m, _ in keys}))
    if old is None:
        return dict(info, status="UNPAIRED", reason="no historical PDE decision")
    require(result["status"] == old["status"].upper(), "different historical decision")
    require(len(keys) == old["accepted_count"], "different historical proper count")
    if shape:
        ref = indexed([legacy_pose(p, metrics.labels) for p in shape["realizations"]])
        require(keys == ref, "different exact proper-motion orbits or interior counts")
    return dict(info, status="MATCH", pde=old["PDE"], decision=result["status"])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("files", nargs="*", type=Path)
    cli.add_argument("--recheck-interiors", action="store_true",
                     help="also recompute interior labels from all supporting triples")
    cli.add_argument("--results", type=Path, default=OUTPUT / "swift-zero-experimental/results",
                     help="directory containing the complete 5FDE results")
    args = cli.parse_args()
    records = catalogue()
    paths = args.files or [args.results / f"{case}.json" for case in records]
    reports, seen = [], set()
    with ctx.workprec(160):
        for path in paths:
            try:
                result = read(path)
                case = result["case"]
                require(case in records and case not in seen, "unexpected or repeated 5FDE case")
                require(args.files or path.stem == case, "filename and case differ")
                seen.add(case)
                report = compare(result, records[case], recheck_interiors=args.recheck_interiors)
            except Exception as exc:
                report = dict(file=str(path), status="MISMATCH", reason=f"{type(exc).__name__}: {exc}")
            reports.append(report)
    counts = Counter(r["status"] for r in reports)
    total = sum(r["proper_count"] for r in reports if r["status"] == "MATCH")
    print(json.dumps(dict(reference="Swift PDE catalogue and Atlas 1.61 exact coordinates",
                          counts=counts, matched_proper_classes=total,
                          comparisons=reports), indent=2))
    return int(bool(counts["MISMATCH"]))


if __name__ == "__main__":
    raise SystemExit(main())
