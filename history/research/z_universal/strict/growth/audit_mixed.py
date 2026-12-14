"""Audit the completed mixed census and its proper contractions.

Run after finish_mixed.py. The --archive option compares full map codes
up to reflection with the old catalogue, independently of the search.
Use --save to write audit.json or --verify to check a previous audit.
"""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

from certify import HERE
from reduce_maps import key, reductions, signature
from compare import ARCHIVE, audit, require


def rows(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def archived(path, deficit):
    """Derive membership from the face cycles, ignoring catalogue labels."""
    old = {}
    with gzip.open(path, "rt") as stream:
        records = json.load(stream)["types"]
    for ref, row in records.items():
        f = row["faces"]
        p, u, rectangle = audit(f)
        if rectangle and 12-p-u == deficit:
            code = key(f)
            require(code not in old, f"duplicate archived map at {ref}")
            old[code] = ref
    return old


def run(folder, deficit, archive=None):
    summary = json.loads((folder/"summary.json").read_text())
    if summary.get("terminal_only"):
        raise ValueError("use finish_terminals.py for a terminal-only census")
    target = str(deficit)
    final = next(s["deficits"][target] for s in reversed(summary["sweeps"]) if target in s["deficits"])
    require(final["angular_exhausted"] and not final["open"] and not final["open_roots"], "unfinished sweep")
    verdicts = rows(folder/f"verdicts{deficit}.jsonl")
    require(len(verdicts) == final["positive"], "missing verdicts")
    realized = {}
    for line, row in enumerate(verdicts, 1):
        require(row["line"] == line and row["status"] in ("realized", "interval", "flat"), "invalid verdict")
        if row["status"] == "realized":
            realized[line] = row["map_code"]

    records = rows(folder/f"types{deficit}.jsonl")
    require([row["line"] for row in records] == list(realized), "wrong realized list")
    maps = {}
    for row in records:
        f = row["faces"]
        p, u, rectangle = audit(f)
        require(rectangle and row["d"] == deficit == 12-p-u, "wrong stratum")
        code = key(f)
        require(code == realized[row["line"]] and code not in maps, "incorrect or duplicate canonical map")
        maps[code] = row["line"], f, p, u

    # A parent may lose a rectangle, a trapezoid, or change deficit.
    # Terminal means there is no admissible proper parent anywhere.
    totals, counts, terminals = Counter(), Counter(), []
    for line, f, p, u in maps.values():
        parents = {k for k, _, _ in reductions(f)}
        if not parents:
            label = "terminal"
            terminals.append(dict(line=line, p=p, u=u, signature=signature(f)))
        elif not parents.isdisjoint(maps):
            label = "with_internal_parent"
        else:
            label = "only_external_parents"
        totals[label] += 1
        counts[p, u, label] += 1
    labels = ["terminal", "with_internal_parent", "only_external_parents"]
    strata = []
    for p in range(12-deficit, -1, -1):
        u = 12-deficit-p
        group = {s: counts[p, u, s] for s in labels}
        strata.append(dict(p=p, u=u, realized=sum(group.values()), **group))
    report = dict(d=deficit, realized=len(maps), **{s: totals[s] for s in labels},
                  by_p_u=strata, terminal_maps=terminals)
    if archive:
        old = archived(archive, deficit)
        report["archive"] = dict(archived=len(old), common=len(old.keys() & maps.keys()),
                                 missing=sorted(old[k] for k in old.keys()-maps.keys()),
                                 extra=sorted(maps[k][0] for k in maps.keys()-old.keys()),
                                 equal=old.keys() == maps.keys())
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, help="Completed census directory")
    parser.add_argument("--d", type=int, choices=range(3, 12), default=11)
    parser.add_argument("--archive", type=Path, nargs="?", const=ARCHIVE, help="Compare the catalogue, optionally at PATH")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--save", action="store_true", help="Write audit.json")
    mode.add_argument("--verify", action="store_true", help="Require exact agreement with audit.json")
    args = parser.parse_args()
    folder = args.folder or HERE.parents[3]/f"output/z-universal/strict/growth/d{args.d}"
    result = run(folder, args.d, args.archive)
    text = json.dumps(result, indent=2)+"\n"
    print(text, end="")
    if args.archive and not result["archive"]["equal"]:
        raise SystemExit(1)
    if args.save:
        (folder/"audit.json").write_text(text)
    if args.verify:
        require(text == (folder/"audit.json").read_text(), "audit mismatch")
