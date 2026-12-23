"""Generate exact unit-edge coordinate tables from Universal Swift output."""

import argparse
import json
import os
import re
import sys
from pathlib import Path

from export import materialize, publish, render
from inputs import read_maps
from jobs import VERSION, atomic, digest, identifier, run, table_job


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "source", type=Path, help="Swift run, realizations.json, results directory or decision JSON"
    )
    p.add_argument(
        "--inputs", type=Path, help="corresponding original input file, Filter JSONL or directory"
    )
    p.add_argument("--case", action="append", help="restrict to a map such as 4FDE37 (repeatable)")
    p.add_argument(
        "--id", action="append", help="print a specific Atlas or CASE-ID realization (repeatable)"
    )
    p.add_argument(
        "--jobs",
        "-j",
        type=int,
        default=min(8, os.cpu_count() or 1),
        help="parallel worker processes",
    )
    p.add_argument(
        "--out",
        type=Path,
        help="write a new directory of JSON tables, CSV indexes and an offline viewer",
    )
    p.add_argument(
        "--resume",
        action="store_true",
        help="reuse verified files in --out for the identical input",
    )
    p.add_argument("--json", action="store_true", help="print the selected tables as a JSON array")
    a = p.parse_args()
    if a.jobs < 1:
        p.error("--jobs must be positive")
    if a.resume and not a.out:
        p.error("--resume requires --out")
    if a.out and (a.id or a.json):
        p.error("--id and --json are for terminal output. Use --case with --out.")
    return a


def prepare(folder, maps, resume):
    if not folder:
        return None
    keys = [
        (
            m["candidate_id"],
            m["input_sha256"],
            m["case"],
            m["status"],
            m["k"],
            [digest(b) for b in m["realizations"]],
        )
        for m in maps
    ]
    spec = {"schema": VERSION, "selection": digest(keys)}
    marker = folder / "selection.json"
    if resume:
        if not marker.is_file() or json.loads(marker.read_bytes()) != spec:
            raise ValueError("Resume needs the same selection, inputs and engine version")
    else:
        if folder.exists() and (not folder.is_dir() or any(folder.iterdir())):
            raise ValueError(f"{folder} is not empty. Use --resume for the same selection.")
        folder.mkdir(parents=True, exist_ok=True)
        atomic(marker, json.dumps(spec, indent=2) + "\n")
    tables = folder / "tables"
    tables.mkdir(exist_ok=True)
    return tables


def map_key(m):
    hit = re.fullmatch(r"(\d+)FDE(\d+)", m["case"])
    return (0, *map(int, hit.groups())) if hit else (1, m["case"])


def main():
    args = parse_args()
    if not __debug__:
        raise ValueError("Run Python with assertions enabled")
    maps = list(read_maps(args.source, args.inputs))
    if args.case:
        missing = set(args.case) - {m["case"] for m in maps}
        if missing:
            raise ValueError(f"Unknown map(s) {sorted(missing)}")
        maps = [m for m in maps if m["case"] in args.case]
    maps.sort(key=map_key)
    folder = prepare(args.out, maps, args.resume)
    pending = set(args.id or ())
    work = []
    for m in maps:
        for b in m["realizations"]:
            keys = {identifier(m, b), f"{m['case']}-{b['id']}"}
            if args.id and keys.isdisjoint(args.id):
                continue
            pending -= keys
            work.append(table_job(m, b, folder))
    if pending:
        raise ValueError(f"Unknown realization(s) {sorted(pending)}")
    result = run(work, min(args.jobs, max(len(work), 1)), verbose=bool(args.out) or len(work) > 20)
    if args.out:
        records = materialize(maps, result)
        summary = publish(args.out, records)
        print(
            f"{summary['maps']} maps, {summary['realizations']} realizations, "
            f"{summary['explicit']} explicit, {summary['joint']} jointly isolated"
        )
        print((args.out / "coordinates.html").resolve())
    elif args.json:
        print(json.dumps([result[j[0]["identifier"]] for j in work], indent=2, allow_nan=False))
    else:
        for m in maps:
            if not m["realizations"] and not args.id:
                print(m["case"], "EMPTY")
            for b in m["realizations"]:
                t = result.get(identifier(m, b))
                if t:
                    print(render(t), end="\n\n")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, ArithmeticError, OSError, ImportError) as exc:
        sys.exit(f"swift-coordinates: {exc}")
