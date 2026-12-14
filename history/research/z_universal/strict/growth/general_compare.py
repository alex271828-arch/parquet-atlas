"""Post-hoc controls for the elementary disk generator.

The seven input parents are chosen from the previous archive. No target
codes are read by general_run.py. Source numbers are one-based row numbers
in elementary-maps.jsonl, independently checked against its map codes.
"""

from collections import defaultdict
from pathlib import Path
import argparse
import gzip
import json

from opening_scope import category, read
from open_vertices import BASE, check, key
from compare import ARCHIVE, audit

ROOT = BASE / "terminal-growth/general"


def compare(folder):
    data = {r["code"]: r["faces"] for r in read("elementary-maps.jsonl")}
    source = {str(i): code for i, code in enumerate(data, 1)}
    selected = {
        r["name"]: key(r["faces"])
        for r in map(
            json.loads, (ROOT / "exception-parents.jsonl").read_text().splitlines()
        )
    }
    check(all(source[n] == k for n, k in selected.items()))
    steps = defaultdict(list)
    best = defaultdict(set)
    for r in read("elementary-steps.jsonl"):
        k = r["child"]
        steps[k].append(r["parent"])
        best[k].add(category(data[k], r))
    with gzip.open(ARCHIVE, "rt") as stream:
        archived = json.load(stream)["types"]
    all_archived = set()
    exceptional = {}
    for name, r in archived.items():
        p, u, rect = audit(r["faces"])
        all_archived.add(key(r["faces"]))
        if not rect or p + u > 9:
            continue
        k = key(r["faces"])
        if k in steps and not best[k].intersection({"edge only", "single face"}):
            exceptional[k] = name
    check(len(exceptional) == 12)
    report = json.loads((folder / "summary.json").read_text())
    by_parent = defaultdict(set)
    for r in map(json.loads, (folder / "types.jsonl").read_text().splitlines()):
        by_parent[r["source"]].add(key(r["faces"]))
    recovered = {
        k: sorted(n for n in selected if k in by_parent[n] and selected[n] in steps[k])
        for k in exceptional
    }
    check(all(recovered.values()))
    children = set().union(*by_parent.values())
    overlap = len(children & data.keys())
    stats = dict(
        source="Seven chosen parent maps from the archived contraction audit",
        unrestricted=report["unrestricted"],
        maximum_vertex_copies=report["maximum_vertex_copies"],
        distinct_children=report["distinct_types"],
        children_in_old_contraction_audit=overlap,
        children_in_old_pass_Z=len(children & all_archived),
        old_exceptions=len(recovered),
        recovered=sum(bool(v) for v in recovered.values()),
        input_parent_lines_by_target={exceptional[k]: v for k, v in recovered.items()},
    )
    (folder / "comparison.json").write_text(json.dumps(stats, indent=2) + "\n")
    print(stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=ROOT / "from-exception-parents")
    compare(parser.parse_args().folder)
