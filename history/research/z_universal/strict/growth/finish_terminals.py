"""Extract terminal pass Z types from one positive-length census.

Every structural verdict is conditional on realizability. Only maps with
no proper contraction require a fold test. No archive or precomputed
geometric verdict is used in discovery. Line numbers always refer to
candidates of the requested deficit in input order.

Use --partial for an interrupted sweep. Its results have the prefix
"partial-" and certify the recorded sample only. Use --verify to replay
the structural decisions and check all fold witnesses without solving
numerical equations.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from finish_mixed import as_jsonl, boxes, decide, direct_length_test, key, links
from propagation import inspect
from reduce_maps import signature


def read_candidates(folder, d, partial):
    summary = json.loads((folder / "summary.json").read_text())
    final = next(s["deficits"][str(d)] for s in reversed(summary["sweeps"])
                 if str(d) in s["deficits"])
    roots = final["open_roots"]
    if len(set(roots)) != final["open"] or bool(roots) == final["angular_exhausted"]:
        raise ValueError("inconsistent root coverage")
    if bool(roots) != partial:
        raise ValueError("--partial is required exactly when open roots remain")
    path = folder / ("partial.jsonl" if partial else "positive.jsonl")
    records = map(json.loads, path.read_text().splitlines())
    candidates = [r["faces"] for r in records if r["d"] == d]
    if len(candidates) != final["positive"]:
        raise ValueError("wrong positive candidate count")
    return final, candidates


def structural(job):
    """No parent geometry is asserted for an unrealizable input."""
    d, i, faces, keep_p = job
    pairs, fans = links(faces)
    word = signature(faces)
    p = word.count("P")
    u = sum(w == "33333" for w, _ in fans)
    if 12-p-u != d or "R" not in word or word.count("Z") < 2:
        raise ValueError(f"wrong stratum at line {i}")
    if not direct_length_test(faces, set(pairs)):
        raise ValueError(f"no positive lengths at line {i}")
    return dict(line=i, map_code=key(faces), p=p, u=u, if_realized=inspect(faces,keep_p=keep_p))


def run(folder, out, d, partial=False, replay=False, workers=1, keep_p=False):
    final, candidates = read_candidates(folder, d, partial)
    prefix = "partial-" if partial else ""
    if keep_p:
        prefix += 'fixed-'
    verdicts = out / f"{prefix}terminal-verdicts{d}.jsonl"
    types = out / f"{prefix}terminal-types{d}.jsonl"
    counts = out / f"{prefix}terminal-summary{d}.json"
    saved = {}
    if replay:
        for line in verdicts.read_text().splitlines():
            row = json.loads(line)
            if "geometry" in row:
                saved[row["line"]] = row["geometry"]

    # The interval program numbers its jobs consecutively. Relabel each
    # result by the original candidate number before exact verification.
    jobs = [(d, i, f, keep_p) for i, f in enumerate(candidates, 1)]
    with ProcessPoolExecutor(workers) as pool:
        apply = pool.map if workers > 1 else map
        rows = list(apply(structural, jobs))
        if len({r["map_code"] for r in rows}) != len(rows):
            raise ValueError("repeated canonical map")
        pending = [r["line"] for r in rows if r["if_realized"]["terminal"]]
        output = boxes([links(candidates[i-1]) for i in pending]) if pending else []
        if len(output) != len(pending):
            raise ValueError("missing interval verdict")
        tasks = []
        for j, (i, result) in enumerate(zip(pending, output), 1):
            if int(result[0]) != j:
                raise ValueError("wrong interval verdict order")
            tasks.append((i, candidates[i-1], [str(i)] + result[1:], saved[i] if replay else None))
        for geom in apply(decide, tasks):
            row = rows[geom["line"]-1]
            if row["map_code"] != geom["map_code"]:
                raise ValueError("wrong map for fold decision")
            row["geometry"] = geom

    realized = [dict(d=d, line=i, faces=candidates[i-1]) for i in pending
                if rows[i-1]["geometry"]["status"] == "realized"]
    decisions = Counter(rows[i-1]["geometry"]["status"] for i in pending)
    reasons = Counter(r["if_realized"]["reason"] for r in rows)
    report = dict(d=d, partial=partial, angular_exhausted=not partial, open_roots=final["open"],
                  angular=final["angular"], positive=len(rows), parent_if_realized=len(rows)-len(pending),
                  terminal_if_realized=len(pending), structural_reasons=dict(sorted(reasons.items())),
                  interval=decisions["interval"], flat=decisions["flat"], terminal_types=len(realized))
    if keep_p:
        report["keep_p"]=True
    if not replay:
        out.mkdir(parents=True, exist_ok=True)
    for path, data in ((verdicts, as_jsonl(rows)), (types, as_jsonl(realized)),
                       (counts, json.dumps(report, indent=2)+"\n")):
        if replay:
            if path.read_text() != data:
                raise ValueError(f"replay mismatch in {path}")
        else:
            path.write_text(data)
    print(report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--d", type=int, choices=range(3, 13), required=True)
    parser.add_argument("--folder", type=Path, required=True, help="Input sweep directory")
    parser.add_argument("--output", type=Path, help="Output directory, defaults to --folder")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--keep-p",action="store_true",help="Forbid contractions losing a pentagon")
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    run(args.folder, args.output or args.folder, args.d, args.partial, args.verify, args.workers, args.keep_p)
