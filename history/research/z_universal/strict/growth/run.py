"""Bounded shared vertex growth for pass Z with rectangles, d = 3,...,12."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import shlex
import os
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
COMPARISON = BASE / "comparison"
sys.path[:0] = [str(COMPARISON), str(BASE / "openings")]
from shared_growth import pack, write_table
from global_collar_menu import angular_rings
from collars import diagram
from implicit_profiles import charge
from direct import direct_length_test
from canon import key


def menu(path, orderer=None):
    stars = tuple(v for n in (3, 4, 5) for v in product((60, 90, 108, 120), repeat=n)
                  if 2*max(v) < sum(v) < 360)
    rings = [r for _, r in angular_rings("PRTAZ", stars)]
    rings.sort(key=lambda r: -len(r))
    domains, _ = diagram(rings, 128, sum(len(r) == 5 for r in rings))
    rows = pack(domains)

    def order(row):
        words = row["fans"]
        if words[0][0] != "4":
            return (1,)
        return (0, -sum(map(charge, words)), sum(w.count("4") for w in words), tuple(words))

    if orderer is not None:
        order = orderer
    rows.sort(key=order)
    nr = sum(order(row)[0] == 0 for row in rows)
    # Stock table format. This placeholder inventory has no effect on the
    # search. The worker replaces every quota and job mask on startup.
    job = dict(inventory=dict(Z=2, P=10), histogram=(4, 0, 0), rows=rows, roots=nr)
    words, roots = write_table(path, [job], 128, 128)
    if len(roots) != nr:
        raise ValueError("incomplete rectangle menu")
    return words, [r["fans"] for r in roots], dict(stars=len(stars), raw=len(rings),
                                                  retained=len(rows), roots=nr)


def compile_worker(folder):
    # Reuse the vertex enumerator verbatim except for one necessary test
    # after scanning the face paths. Fail if its insertion site changes.
    src = (COMPARISON / "vertex_growth.cpp").read_text()
    includes = "void visit(State &s) {"
    test = "    if (grid && !propagate(s, a)) {"
    if src.count(includes) != 1 or src.count(test) != 1:
        raise ValueError("expected vertex_growth.cpp hooks are missing")
    src = src.replace(includes, '#include "metric.hpp"\n' + includes)
    src = src.replace(test, "    if (!side_lengths(s, a)) return;\n" + test)
    (folder / "worker.hpp").write_text(src)
    worker = folder / "grow"
    subprocess.run([*shlex.split(os.environ.get("CXX", "c++")), "-O3", "-std=c++17",
                    "-I", folder, "-I", COMPARISON, "-I", HERE, HERE / "growth.cpp",
                    "-o", worker], check=True)
    return worker


def decode(line, words):
    bit, *faces = line.split()
    result = []
    stars = {}
    for face in faces:
        vs, labels = [], []
        for dart in face.split(","):
            v, w = map(int, dart.split("/"))
            vs.append(v)
            labels.append(int(words[w][0]))
            stars.setdefault(v, []).append(labels[-1])
        result.append((vs, labels))
    d = 12 - sum(len(vs) == 5 for vs, _ in result) - sum(w == [3]*5 for w in stars.values())
    if (d != 3+int(bit) or not any(w == [4]*4 for _, w in result)
            or sum(len(w) == 4 and w[0] != w[2] for _, w in result) < 2):
        raise ValueError("closed map has wrong deficit or missing mandatory face")
    return d, result


def sweep(folder, worker, words, roots, lo, hi, cap):
    start = monotonic()
    path = folder / "maps"
    process = subprocess.run([worker, folder / "table", str(len(roots)), str(lo), str(hi),
                              str(cap), path], check=True, capture_output=True, text=True)
    log = [list(map(int, line.split())) for line in process.stdout.splitlines()]
    if [x[0] for x in log] != list(range(len(roots))):
        raise ValueError("missing root verdict")
    report = dict(first=lo, last=hi, cap=cap, nodes=sum(t[1] for t in log),
                  rooted=sum(t[2] for t in log), roots_open=sum(t[3] != 0 for t in log),
                  growth_seconds=round(monotonic()-start, 3), deficits={})
    print(report, flush=True)
    counts = Counter()
    seen = {d: {} for d in range(lo, hi+1)}
    with path.open() as stream:
        for line in stream:
            d, faces = decode(line, words)
            seen[d][key(faces)] = faces
            counts[d] += 1
    if sum(counts.values()) != report["rooted"]:
        raise ValueError("missing maps")
    positive = {}
    for d, candidates in seen.items():
        interrupted = [i for i, _, _, cut in log if cut & (1 << (d-3))]
        survivors = {}
        for code, faces in candidates.items():
            edges = {tuple(sorted((x, v[j-1]))) for v, w in faces for j, x in enumerate(v)}
            if direct_length_test(faces, edges):
                survivors[code] = faces
        result = dict(open=len(interrupted), rooted=counts[d], angular=len(candidates),
                      positive=len(survivors), angular_exhausted=not interrupted)
        print(d, result, flush=True)
        report["deficits"][d] = dict(result, open_roots=interrupted)
        if not interrupted:
            positive[d] = survivors
    return report, positive


def run(output, cap, retry, only=None):
    start = monotonic()
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        worker = compile_worker(folder)
        words, roots, stats = menu(folder / "table")
        print(stats, flush=True)
        first, positive = sweep(folder, worker, words, roots, only or 3, only or 12, cap)
        runs = [first]
        if only is None and 12 not in positive and retry > cap:
            last, extra = sweep(folder, worker, words, roots, 12, 12, retry)
            runs.append(last)
            positive.update(extra)
    with (output / "positive.jsonl").open("w") as stream:
        for d, survivors in sorted(positive.items()):
            for code, faces in sorted(survivors.items()):
                data = dict(d=d, faces=faces)
                print(json.dumps(data, separators=(",", ":")), file=stream)
    summary = dict(menu=stats, sweeps=runs, angular_exhausted=sorted(positive),
                   geometry_checked=False, elapsed_seconds=round(monotonic()-start, 3),
                   root_words=roots)
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=BASE.parents[1] / "output/z-universal/strict/growth")
    parser.add_argument("--only", type=int, choices=range(3, 13))
    parser.add_argument("--cap", type=int, default=10_000)
    parser.add_argument("--retry-12", type=int, default=500_000)
    args = parser.parse_args()
    if min(args.cap, args.retry_12) < 1:
        parser.error("caps must be positive")
    run(args.output, args.cap, args.retry_12, args.only)
