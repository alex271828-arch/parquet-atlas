"""Decide all d=12 candidates or verify the saved witnesses without a numerical solver."""
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import os
import shlex
import subprocess

from certify import HERE, links, verify, check
from reduce_maps import key, edges
from direct import direct_length_test


def boxes(rows):
    data = []
    for i, (pairs, fans) in enumerate(rows, 1):
        data.append(f"{i} {len(fans)} {len(pairs)}")
        for w, rays in fans:
            data.append(" ".join([w] + list(map(str, rays))))
    with TemporaryDirectory() as tmp:
        prog = Path(tmp) / "intervals"
        subprocess.run([*shlex.split(os.environ.get("CXX", "c++")), "-O3", "-std=c++20",
                        HERE/"link_boxes.cpp", "-o", prog], check=True)
        result = subprocess.run([prog], text=True, input="\n".join(data)+"\n",
                                capture_output=True, check=True)
    return [line.split() for line in result.stdout.splitlines()]


def run(folder, replay):
    report = json.loads((folder / "summary.json").read_text())
    if report.get("terminal_only"):
        raise ValueError("use finish_terminals.py for a terminal-only census")
    final = next(s["deficits"]["12"] for s in reversed(report["sweeps"])
                 if "12" in s["deficits"])
    check(final["angular_exhausted"])
    objs = [json.loads(line) for line in (folder / "positive.jsonl").read_text().splitlines()]
    candidates = [o["faces"] for o in objs if o["d"] == 12]
    check(len(candidates) == final["positive"] == len({key(f) for f in candidates}))
    rows = [links(fs) for fs in candidates]
    output = boxes(rows)
    check(len(rows) == len(output))
    path = folder / "verdicts12.jsonl"
    if replay:
        saved = [json.loads(line) for line in path.read_text().splitlines()]
        check(len(rows) == len(saved))
    else:
        from recognize import suggest
    results, types = [], []
    counts = Counter()
    for i, ((pairs, fans), line, faces) in enumerate(zip(rows, output, candidates), 1):
        j, excluded, nodes, depth = map(int, line[:4])
        check(j == i and excluded in (0, 1) and direct_length_test(faces, set(pairs)))
        row = dict(line=i, map_code=key(faces), nodes=nodes, depth=depth)
        if excluded:
            row.update(status="interval")
        else:
            check(len(line[4:]) == len(pairs))
            cert = (saved[i-1]['witness'] if replay else suggest(fans, list(map(float,line[4:]))))
            flat = verify(fans, len(pairs), cert)
            row.update(status="flat" if flat else "realized", flat=flat, witness=cert)
            if not flat:
                types.append(dict(d=12, line=i, faces=faces))
        if replay:
            check(row == saved[i-1])
        results.append(row)
        counts[row["status"]] += 1
        if not replay and i % 50 == 0:
            print(i, counts, flush=True)
    print(counts)
    for name, items in [(path, results), (folder / "types12.jsonl", types)]:
        data = "".join(json.dumps(o, separators=(",",":"))+"\n" for o in items)
        if replay:
            check(name.read_text() == data)
        else:
            name.write_text(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE.parents[3]/"output/z-universal/strict/growth")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run(args.folder, args.verify)
