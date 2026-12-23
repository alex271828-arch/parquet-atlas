"""Compare fresh single-process decisions with the 23 archived k=2 shared-hinge cases."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
from statistics import median, mean
import subprocess
import sys
from time import perf_counter

import hinge_solver

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUTPUT = ROOT / "output"
RUNS = OUTPUT / "swift-two-experimental"
CASES = RUNS / "catalogue-001/inputs"
TIMES = OUTPUT / "srp-forge-timing/shared-hinge-by-parameter.csv"


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def read(path):
    return json.loads(path.read_bytes())


def run(*args):
    t = perf_counter()
    cmd = subprocess.run(
        [HERE / "swift-two", "--engine", "hinges", *args], capture_output=True, text=True
    )
    seconds = perf_counter() - t
    if cmd.returncode or cmd.stderr:
        raise RuntimeError((cmd.args, cmd.stdout, cmd.stderr))
    return seconds


def compare(row, new, seconds, previous):
    name = row["case"]
    old = read(ROOT / row["source"])
    first = read(OUTPUT / f"srp-forge-2.1/run-001/pass-04/cases/{name}/current.json")
    face_record = read(CASES / f"{name}.json")
    sources = [new, old, first, face_record, previous]
    if len({r["candidate_id"] for r in sources}) != 1 or new["case"] != name:
        raise ValueError(f"Wrong input for {name}")
    if old["method"] != "shared-hinge-census" or old["case"] != name:
        raise ValueError(f"Unexpected historical method for {name}")
    folder = (ROOT / row["source"]).parents[2]
    stage_path = (folder / old["result"]).parent / "square-walk-census/stages.json"
    stage = read(stage_path)[-1]
    if stage["method"] != "Shared physical hinges" or stage["status"] != old["status"].upper():
        raise ValueError(f"Unexpected final stage for {name}")
    status = {"excluded": "EMPTY", "complete": "COMPLETE"}[old["status"]]
    if (new["status"], new["proper_count"]) != (status, old["count"]):
        raise ValueError(f"Verdict or count mismatch for {name}")
    retry = first["attempt"] != old["attempt"]
    if retry and (first["status"], first["reason"]) != ("open", "timeout"):
        raise ValueError(f"Unexpected initial result for {name}")
    lost = first["elapsed"] if retry else 0
    cert = new["certificate"]
    stats = cert["coverage"]
    return dict(
        case=name,
        status=status,
        proper_count=old["count"],
        spatial=previous["status"],
        swift_s=seconds,
        internal_s=new["elapsed_seconds"],
        shared_hinges_s=stage["seconds"],
        shared_hinges_ratio=stage["seconds"] / seconds,
        forge_s=old["elapsed"],
        forge_ratio=old["elapsed"] / seconds,
        forge_workers=old["workers"],
        initial_timeout_s=lost,
        forge_with_timeouts_s=old["elapsed"] + lost,
        radicals=cert["plan"]["radicals"],
        **{
            k: stats[k]
            for k in (
                "nodes",
                "bisections",
                "joint_checks",
                "joint_rejections",
                "table_rejections",
                "local_rejections",
                "terminals",
            )
        },
        candidate_id=new["candidate_id"],
        forge_record=row["source"],
        stage_record=str(stage_path.relative_to(ROOT)),
    )


def summarize(rows):
    def dist(k):
        v = [r[k] for r in rows]
        return dict(total=sum(v), mean=mean(v), median=median(v), low=min(v), high=max(v))

    totals = {
        k: dist(k)
        for k in (
            "swift_s",
            "internal_s",
            "replay_s",
            "with_replay_s",
            "shared_hinges_s",
            "forge_s",
            "forge_with_timeouts_s",
        )
    }
    return dict(
        maps=len(rows),
        matches=len(rows),
        replays=len(rows),
        decisions=Counter(r["status"] for r in rows),
        spatial=Counter(r["spatial"] for r in rows),
        proper_count=sum(r["proper_count"] for r in rows),
        times=totals,
        shared_hinges_ratio=totals["shared_hinges_s"]["total"] / totals["swift_s"]["total"],
        shared_hinges_ratio_with_replay=totals["shared_hinges_s"]["total"]
        / totals["with_replay_s"]["total"],
        forge_ratio=totals["forge_s"]["total"] / totals["swift_s"]["total"],
        fastest=min(rows, key=lambda r: r["swift_s"])["case"],
        slowest=max(rows, key=lambda r: r["swift_s"])["case"],
        min_shared_hinges_ratio=min(r["shared_hinges_ratio"] for r in rows),
        radicals=Counter(r["radicals"] for r in rows),
        counters={
            k: sum(r[k] for r in rows)
            for k in (
                "nodes",
                "bisections",
                "joint_checks",
                "joint_rejections",
                "table_rejections",
                "local_rejections",
                "terminals",
            )
        },
        machine=platform.machine(),
        platform=platform.platform(),
        python=platform.python_version(),
        executable_sha256=sha256(hinge_solver.build().read_bytes()).hexdigest(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out.resolve()
    cohort = [r for r in table(TIMES) if r["k"] == "2"]
    names = [r["case"] for r in cohort]
    if len(set(names)) != 23 or len(names) != 23:
        raise ValueError("Cohort changed")
    os.environ["SWIFT_PYTHON"] = sys.executable
    hinge_solver.build()
    out.mkdir(parents=True, exist_ok=False)
    elapsed = {}
    for name in names:
        elapsed[name] = run(CASES / f"{name}.json", "--out", out / f"{name}.json")
        print(f"{name} solved in {elapsed[name]:.4f} s", flush=True)

    previous = {r["case"]: r for r in table(RUNS / "cases.csv")}
    rows = []
    for row in cohort:
        name = row["case"]
        path = out / f"{name}.json"
        item = compare(row, read(path), elapsed[name], previous[name])
        item["replay_s"] = run(CASES / f"{name}.json", "--replay", path)
        item["with_replay_s"] = item["swift_s"] + item["replay_s"]
        print(name, item["status"], item["proper_count"], "MATCH, replay OK", flush=True)
        rows.append(item)
    with (out / "cases.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    report = json.dumps(summarize(rows), indent=2) + "\n"
    (out / "summary.json").write_text(report)
    print(report)


if __name__ == "__main__":
    main()
