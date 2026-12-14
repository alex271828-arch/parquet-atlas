"""Match folds on a completed positive-length census, allowing pentagons.

Read summary.json and positive.jsonl from the census directory. Save the
verdicts, realized maps and counts there. With --verify, rerun the interval
exclusions and check the saved algebraic witnesses without a nonlinear
solver. A failed numerical search leaves the census unresolved.

Use --partial only for an interrupted sweep. This reads partial.jsonl and
keeps all sample output in files prefixed with "partial-".
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from certify import HERE, check, links
from direct import direct_length_test
from finish12 import boxes
from pentagon_links import suggest, verify
from reduce_maps import key


def decide(job):
    i, faces, line, replay = job
    pairs, fans = links(faces)
    j, excluded, nodes, depth = map(int, line[:4])
    check(j == i and excluded in (0, 1) and direct_length_test(faces, set(pairs)))
    row = dict(line=i, map_code=key(faces), nodes=nodes, depth=depth)
    if excluded:
        row.update(status="interval")
    else:
        check(len(line[4:]) == len(pairs))
        try:
            cert = replay['witness'] if replay is not None else suggest(fans, list(map(float, line[4:])))
            flat = verify(fans, len(pairs), cert)
        except Exception as error:
            raise ArithmeticError(f"Unresolved candidate {i}") from error
        row.update(status="flat" if flat else "realized", flat=flat, witness=cert)
    if replay is not None:
        check(row == replay)
    return row


def as_jsonl(rows):
    return "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in rows)


def run(folder, deficit=11, replay=False, workers=1, partial=False):
    summary = json.loads((folder/"summary.json").read_text())
    if summary.get("terminal_only"):
        raise ValueError("use finish_terminals.py for a terminal-only census")
    target = str(deficit)
    final = next(s["deficits"][target] for s in reversed(summary["sweeps"]) if target in s["deficits"])
    if partial:
        roots = final["open_roots"]
        if final["angular_exhausted"] or not roots or final["open"] != len(set(roots)):
            raise ValueError("--partial requires a census with recorded open roots")
    elif not final["angular_exhausted"] or final.get("open", 0) or final.get("open_roots"):
        raise ValueError(f"Angular search for d={deficit} did not finish")
    source = folder / ("partial.jsonl" if partial else "positive.jsonl")
    prefix = "partial-" if partial else ""
    raw = (json.loads(line) for line in source.read_text().splitlines())
    fs = [o["faces"] for o in raw if o["d"] == deficit]
    check(len(fs) == final["positive"] == len({key(f) for f in fs}))
    rows = [links(f) for f in fs]
    for f, (_, fans) in zip(fs, rows):
        p = sum(len(v) == 5 for v, w in f)
        u = sum(w == "33333" for w, rays in fans)
        check(deficit == 12-p-u and any(w == [4]*4 for v, w in f))
        check(sum(len(w) == 4 and w[0] != w[2] for v, w in f) >= 2)
    output = boxes(rows)
    check(len(rows) == len(output))
    path = folder/f"{prefix}verdicts{deficit}.jsonl"
    if replay:
        saved = [json.loads(line) for line in path.read_text().splitlines()]
        check(len(rows) == len(saved))
    else:
        saved = [None] * len(rows)
    jobs = [(i, f, line, r) for i, (f, line, r) in enumerate(zip(fs, output, saved), 1)]
    if workers == 1:
        results = list(map(decide, jobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            results = list(pool.map(decide, jobs))
    types = [dict(d=deficit, line=r["line"], faces=f)
             for r, f in zip(results, fs) if r["status"] == "realized"]
    counts = Counter(r["status"] for r in results)
    fields = Counter(len(r["witness"]["polynomial"])-1 for r in results if r["status"] == "realized")
    report = dict(d=deficit, angular=final["angular"], positive=len(fs),
                  interval=counts["interval"], flat=counts["flat"], realized=counts["realized"],
                  strict_witness_polynomial_degrees=dict(sorted(fields.items())))
    if partial:
        report.update(partial=True, angular_exhausted=False, open_roots=final["open"])
    for file, text in ((path, as_jsonl(results)), (folder/f"{prefix}types{deficit}.jsonl", as_jsonl(types)),
                       (folder/f"{prefix}geometry{deficit}.json", json.dumps(report, indent=2)+"\n")):
        if replay:
            check(file.read_text() == text)
        else:
            file.write_text(text)
    print(report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, help="Directory containing summary.json and positive.jsonl")
    parser.add_argument("--d", type=int, choices=range(3, 12), default=11)
    parser.add_argument("--partial", action="store_true", help="Analyze only the sample of an interrupted sweep")
    parser.add_argument("--verify", action="store_true", help="Check the saved results without writing files")
    parser.add_argument("--workers", type=int, default=1, help="Parallel processes for exact link decisions")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    folder = args.folder or HERE.parents[3]/f"output/z-universal/strict/growth/d{args.d}"
    run(folder, args.d, args.verify, args.workers, args.partial)
