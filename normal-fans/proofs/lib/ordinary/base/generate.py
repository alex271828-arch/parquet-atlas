"""From-scratch A9 disk growth when there are no pentagonal chambers."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

OUTPUT = Path(__file__).resolve().parents[2]
NOP = QUADS = Path(__file__).resolve().parent
sys.path.insert(0, str(NOP))
import settle
from settle import balance, metric, rings

PARTS = ("nop", "quads")


def check(c, part):
    """Check the incidence and sector conventions of the two disk generators."""
    k, n, o = zip(*c)
    end = list(range(len(c)))
    assert sorted(n) == sorted(o) == end
    assert all(o[i] != i and o[o[i]] == i for i in end)
    nodes = list(rings(n))
    faces = list(rings([n[j] for j in o]))
    assert len(nodes) + len(faces) == 2 + len(c) // 2
    assert all(t in (3, 4, 5, 6, 8, 10) for t in k)
    for u in nodes:
        labels = {k[i] for i in u}
        assert sum(360 // k[i] for i in u) == 360
        assert len(labels) == 1 or labels == {3, 6}
    sizes = set(map(len, faces))
    assert sizes <= {3, 4}
    assert (3 in sizes) == (part == "nop")


def grow(folder, part):
    if part == "nop":
        cmd = [NOP / "grow.py", "--stats", folder / "roots.csv"]
    else:
        cmd = [QUADS / "enumerate_quads.py"]
    with (folder / f"{part}.raw").open("wb") as rows, (folder / f"{part}.log").open("wb") as log:
        subprocess.run([sys.executable, "-B", *cmd], check=True, stdout=rows, stderr=log, cwd=folder)


def normalize(folder, part):
    records = settle.maps(folder / f"{part}.raw")
    stats = Counter(rooted=sum(records.values()), distinct=len(records))
    if part == "nop":
        with (folder / "roots.csv").open() as fp:
            roots = list(csv.DictReader(fp))
        assert len({r["root"] for r in roots}) == len(roots)
        assert sum(int(r["out"]) for r in roots) == stats["rooted"]
        stats["states"] = sum(int(r["calls"]) for r in roots)
    print(part, "closures", stats["rooted"], "canonical", stats["distinct"], flush=True)
    accepted = {}
    ledger = []
    for i, c in enumerate(sorted(records)):
        check(c, part)
        row = {"index": i, "multiplicity": records[c]}
        ledger.append(row)
        if part == "nop":
            # A normalized fan can fail strict equilibrium solely because
            # some of its auxiliary diagonals must carry zero weight.
            assert metric.verify(c, {"kind": "propagated"})
            forced = settle.support(c)
            if forced is None:
                stats["mandatory_zero"] += 1
                row["outcome"] = "mandatory_zero"
                continue
            if forced:
                row["forced"] = sorted(forced)
                stats["forced_deletions"] += 1
                c = settle.drop(c, forced | {c[d][2] for d in forced})
                _, n, o = zip(*c)
                if all(len(f) == 4 for f in rings([n[d] for d in o])):
                    stats["moved_to_quads"] += 1
                    row["outcome"] = "all_quadrilaterals"
                    continue
                check(c, part)
                assert metric.verify(c, {"kind": "propagated"})
            cert = balance.solve(c)
            assert cert["kind"] == "positive" and balance.verify(c, cert)
        key = ("n" if part == "nop" else "Q") + f"{i:02d}"
        row["outcome"] = accepted.setdefault(c, key)
    maps = {key: c for c, key in accepted.items()}
    stats["emitted"] = len(maps)
    print(part, dict(stats), flush=True)
    return maps, {"stats": stats, "ledger": ledger}


def payload(data):
    return json.dumps(data, separators=(",", ":")) + "\n"


def run(root, parts, replay=False):
    all_maps = {}
    record = {}
    for part in parts:
        if not replay:
            print("Growing", part, flush=True)
            grow(root, part)
        maps, audit = normalize(root, part)
        assert all_maps.keys().isdisjoint(maps)
        all_maps.update(maps)
        record[part] = audit
    for name, data in (("audit.json", record), ("maps.json", all_maps)):
        path = root / name
        if replay:
            assert path.read_text() == payload(data), path
        else:
            path.write_text(payload(data))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--part", choices=PARTS, help="default grows both branches")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--audit", action="store_true", help="replay support and map collection from saved closures")
    mode.add_argument("--regrow", action="store_true", help="rerun the generators and compare raw streams and results")
    args = ap.parse_args()
    dest = args.outdir.resolve()
    selected = (args.part,) if args.part else PARTS
    if args.audit or args.regrow:
        saved = tuple(json.loads((dest / "audit.json").read_text()))
        assert saved and all(p in PARTS for p in saved)
        if args.part and saved != selected:
            ap.error("The part does not match the run being checked")
        selected = saved
    if args.audit:
        run(dest, selected, replay=True)
    else:
        dest.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=dest) as staging:
            tmp = Path(staging)
            files = ["audit.json", "maps.json"]
            for p in selected:
                files.extend((p + ".raw", p + ".log"))
            if "nop" in selected:
                files.append("roots.csv")
            if not args.regrow and any((dest / name).exists() for name in files):
                ap.error("Use a new output folder or --audit or --regrow for existing results")
            run(tmp, selected)
            for name in files:
                if args.regrow:
                    # Timing diagnostics are expected to vary.
                    if not name.endswith(".log"):
                        assert (tmp / name).read_bytes() == (dest / name).read_bytes(), name
                else:
                    (tmp / name).replace(dest / name)
    print("Verified" if args.audit or args.regrow else "Generated", dest / "maps.json", flush=True)


if __name__ == "__main__":
    main()
