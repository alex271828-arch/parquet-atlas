"""Generate fresh proof records from the declared mathematical inputs."""

import argparse
import csv
import gzip
import json
import subprocess
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from bounds import initial_stars


def encoded(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode("ascii")


def compressed(path, records):
    with path.open("wb") as f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as stream:
            for record in records:
                stream.write(encoded(record))


def generate_c3(folder, stars):
    from five import triangular_pass

    with (HERE / "input/order.tsv").open(encoding="utf-8", newline="") as source:
        last = list(csv.DictReader(source, delimiter="\t"))[-1]
    if (last["seed"], last["word"], last["pass_id"]) != ("C3", "3 3 3", "28-C3"):
        raise ValueError("Expected the all-triangle terminal pass")
    evidence = folder / "evidence" / last["pass_id"]
    results = folder / "results" / last["pass_id"]
    evidence.mkdir()
    results.mkdir(parents=True)
    ledger, codes = triangular_pass()
    (evidence / "candidates.json").write_bytes(encoded(ledger))
    compressed(results / "types.jsonl.gz",
               ({"id": sha256(repr(c).encode("ascii")).hexdigest(), "darts": c} for c in codes))
    outcomes = Counter(row.get("reason", "standard" if "standard" in row else "finite")
                       for row in ledger)
    (folder / "receipt.json").write_bytes(encoded({"task": last["seed"], "stars": len(stars),
                                                 "candidates": len(ledger), "outcomes": outcomes}))


def generate_menu(folder, stars):
    from angular import five_menu

    with (HERE / "input/order.tsv").open(encoding="utf-8", newline="") as source:
        tail = list(csv.DictReader(source, delimiter="\t"))[-5:]
    words = tuple("".join(row["word"].split()) for row in tail)
    if words != ("3366", "55555", "3636", "4444", "333"):
        raise ValueError("Expected the five terminal face words")
    links, rings, cells, trace = five_menu(words)
    path = folder / "evidence/five"
    path.mkdir()
    menu = {"stars": links, "collars": rings,
            "cells": [[format(mask, "032x") for mask in row] for row in cells]}
    compressed(path / "menu.json.gz", [menu])
    (folder / "receipt.json").write_bytes(encoded({"task": "five-menu", "stars": len(stars),
                                                 "search_space": trace}))


TASKS = {"C3": generate_c3, "five-menu": generate_menu, "five-bases": generate_menu, "B": None, "all": None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["fresh", "collect", "assemble"])
    parser.add_argument("--task", required=True, choices=TASKS, help="generate just this part of the proof")
    parser.add_argument("--out", type=Path, required=True, help="a new output directory")
    parser.add_argument("--workers", type=int, default=4, help="maximum number of worker processes")
    parser.add_argument("--jobs", type=Path, help="completed worker jobs, for assemble this is the optional hex/ parent")
    parser.add_argument("--pass-b", type=Path, help="completed B run for assemble")
    parser.add_argument("--five", type=Path, help="completed five-bases run for assemble")
    args = parser.parse_args()
    if args.workers < 1 or args.workers > 1024:
        parser.error("choose between 1 and 1024 workers")
    if args.mode == "collect" and (args.task not in ("five-bases", "B") or args.jobs is None):
        parser.error("collect requires --task five-bases or --task B, and --jobs")
    if args.mode == "fresh" and args.jobs is not None:
        parser.error("fresh computations cannot consume earlier jobs")
    if args.mode == "assemble":
        if args.task != "all" or args.pass_b is None or args.five is None:
            parser.error("assemble requires --task all, --pass-b and --five")
    elif args.pass_b is not None or args.five is not None:
        parser.error("component paths require assemble")
    out = args.out.absolute()
    if out.exists() or out.is_symlink():
        parser.error("choose a new output directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    # Leave an interrupted expensive run marked as partial. Only a successful
    # build can publish a final receipt under the requested name.
    folder = out.with_name(out.name + ".partial")
    if folder.exists() or folder.is_symlink():
        parser.error("choose a new output path to preserve the partial run")
    (folder / "evidence").mkdir(parents=True)
    stars = initial_stars()
    (folder / "evidence/stars.json").write_bytes(encoded(stars))
    if args.task == "all":
        from reconcile import components, census
        sources = (args.pass_b, args.five) if args.mode == "assemble" else None
        components(folder, args.workers, sources=sources)
        report = census(folder, args.workers, collect=args.jobs)
        receipt = dict(task=args.task, traversal=args.mode, stars=len(stars),
                       hexagon_search="collect" if args.jobs else "fresh", **report)
        (folder / "receipt.json").write_bytes(encoded(receipt))
        folder.rename(out)
        return
    if args.task == "B":
        from five import configure
        configure()
        from pass_b import enumerate_pass
        report = enumerate_pass(folder, args.workers, collect=args.jobs)
        receipt = dict(task=args.task, traversal=args.mode, stars=len(stars), **report)
        (folder / "receipt.json").write_bytes(encoded(receipt))
        folder.rename(out)
        return
    TASKS[args.task](folder, stars)
    subprocess.run([sys.executable, "-I", "-B", str(HERE / "check.py"), str(folder)], check=True)
    if args.task == "five-bases":
        from five import enumerate_bases
        receipt = json.loads((folder / "receipt.json").read_bytes())
        (folder / "receipt.json").unlink()
        report = enumerate_bases(folder, args.workers, collect=args.jobs)
        receipt.update(task=args.task, traversal=args.mode, **report)
        (folder / "receipt.json").write_bytes(encoded(receipt))
    folder.rename(out)


if __name__ == "__main__":
    main()
