"""Reproduce the V=22 face-by-face search with endpoint lookahead.

Run python3.10 research/z_universal/comparison/face_lookahead.py --compare
after generating the vertex-growth controls. Without --compare, only the
five face words and the four prescribed counts enter the calculation.

An attached face must leave both ends of its new edge completable. The
C++ program first tabulates every possible path of zero to four intervening
sectors around one vertex. These paths allow arbitrary reuse of collars.
Consequently every actual continuation is represented. The shortest menu
of possible partners is chosen after applying these two endpoint tests.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from collars import CollarTable, pack
from collar_inventory import vertex_type, role
from collar_search import output_map, register_surface
from eight_tiles import write_table
from global_collar_menu import filtered_menu
from implicit_profiles import charge, degree_histograms, prepare
from pass_z import evaluate

OUTPUT = HERE.parents[2] / "output/z-universal"
T, R, U, P = 6, 7, 10, 0
# A and Z have the same total angle counts. All splits with at least two
# trapezoids are searched by prescribing U and retaining the cyclic markings.
COUNTS = dict(T=T, R=R, A=U-2, Z=2, P=P)


def write_bounds(path, words, histogram, kinds):
    labels = sorted({role(w) for w in words})
    types = sorted({vertex_type(w) for w in words})
    resources = (*histogram, 3*T+2*U, 4*R, 5*P, 2*U, 24-2*P)
    with path.open("w") as stream:
        print(T, R, U, P, file=stream)
        print(len(kinds), *("TRQP".index(k) for k in kinds), file=stream)
        print(len(labels), len(types), *resources, file=stream)
        print(*(labels.index(role(w)) for w in words), file=stream)
        for label in labels:
            w = vertex_type(label)
            rotations = (w[i:] + w[:i] for i in range(len(w)))
            print(types.index(w), sum(role(r) == label for r in rotations), file=stream)
        for w in types:
            degrees = [int(len(w) == d) for d in (3, 4, 5)]
            print(*degrees, *(w.count(k) for k in "3456"), charge(w), file=stream)


def sew(folder, binary, rows, histogram, records):
    eligible, kinds, _, roots = prepare(rows, histogram, COUNTS, True, None)
    if not roots:
        return dict(histogram=histogram, roots=0, nodes=0, rooted=0)
    words = sorted({w[i:] + w[:i] for row in eligible for s in row["fans"]
                    for w in (s, s[0]+s[:0:-1]) for i in range(len(w))})
    table, bounds, maps = (folder / k for k in ("table", "bounds", "maps"))
    write_table(eligible, table)
    write_bounds(bounds, words, histogram, kinds)
    run = subprocess.run([binary, table, bounds, str(roots), maps],
                         capture_output=True, text=True, check=True)
    stats = [line.split() for line in run.stdout.splitlines()]
    if [int(r[0]) for r in stats] != list(range(roots)):
        raise RuntimeError("Missing root completion")
    rooted = 0
    with maps.open() as stream:
        for line in stream:
            rooted += 1
            surface = []
            for face in line.split():
                darts = [tuple(map(int, dart.split("/"))) for dart in face.split(",")]
                surface.append(([v for v, _ in darts], [int(words[i][0]) for _, i in darts]))
            result = output_map(surface)
            counts = Counter(f["type"] for f in result["faces"])
            if (counts["T"], counts["R"], counts["A"]+counts["Z"], counts["P"]) != (T, R, U, P):
                raise RuntimeError("Unexpected face counts")
            if counts["Z"] >= 2:
                register_surface(records, result)
    if rooted != sum(int(r[2]) for r in stats):
        raise RuntimeError("Missing map record")
    return dict(histogram=histogram, roots=roots, nodes=sum(int(r[1]) for r in stats), rooted=rooted)


def run(folder, binary, bins, compare, metric_ms):
    table = CollarTable(COUNTS)
    start = monotonic()
    _, domains = filtered_menu(table, bins)
    rows = pack(domains)
    sewing = monotonic()
    records = {}
    darts = 3*T + 4*(R+U) + 5*P
    jobs = [sew(folder, binary, rows, hist, records) for hist in degree_histograms(table.vertices, darts)]
    end = monotonic()
    decisions = {}
    for key, record in sorted(records.items()):
        decisions[key] = evaluate(record, bins, metric_ms)["decision"]
    totals = Counter(row["stage"] for row in decisions.values())
    verified = None
    if compare:
        # The other enumeration only enters here, after every decision.
        reference = json.loads(Path(str(compare).format(bins=bins)).read_text())
        expected = {m["id"]: m["canonical_code"] for m in reference["maps"]}
        if expected != {key: row["canonical_code"] for key, row in records.items()}:
            raise RuntimeError("Canonical maps disagree with the vertex-first search")
        verified = True
    return dict(bins=bins, collar_seconds=round(sewing-start, 4), sewing_seconds=round(end-sewing, 4),
                geometry_seconds=round(monotonic()-end, 4), histograms=jobs,
                roots=sum(j["roots"] for j in jobs), nodes=sum(j["nodes"] for j in jobs),
                rooted=sum(j["rooted"] for j in jobs), maps=len(records),
                canonical_codes_match=verified, stages=totals, decisions=decisions,
                exhausted=all(d["status"] != "unknown" for d in decisions.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", nargs="?", type=Path,
                        const=OUTPUT / "vertex-growth-22-{bins}.json",
                        help="Optional second enumerator report with {bins} placeholder")
    parser.add_argument("--output", type=Path, default=OUTPUT / "face-lookahead.json")
    parser.add_argument("--metric-ms", type=int, default=10000)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        binary = folder / "sew"
        cxx = shlex.split(os.environ.get("CXX", "c++"))
        subprocess.run([*cxx, "-O3", "-std=c++17", HERE / "face_lookahead.cpp", "-o", binary], check=True)
        runs = []
        for bins in (16, 32):
            result = run(folder, binary, bins, args.compare, args.metric_ms)
            print({k: v for k, v in result.items() if k not in ("histograms", "decisions")}, flush=True)
            runs.append(result)
    data = dict(counts=dict(T=T, R=R, oblique=U, P=P), workers=1, metric_ms=args.metric_ms, runs=runs)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(data, indent=1) + "\n")
    return 0 if all(r["exhausted"] for r in runs) else 2


if __name__ == "__main__":
    raise SystemExit(main())
