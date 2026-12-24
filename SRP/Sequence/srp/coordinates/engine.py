"""Generate and verify exact unit-edge tables from Universal Swift decisions."""

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
from pathlib import Path
from time import monotonic

from .export import atomic, materialize, publish, render
from .inputs import cached, digest, identifier, read_maps, selection, table_job


def verify_explicit(table, rows):
    """Re-evaluate every emitted formula from its serialized definitions.

    These are generated expressions, never source text from the Swift record.
    In particular the original FLINT root index is used to resolve conjugates.
    """
    from srp.exact.algebraic import A

    from .arithmetic import constant_values, scalar_reader, symbols_for
    from .frames import Frame, apply_frame

    expected = apply_frame(Frame.from_dict(table["frame"]), rows)
    symbols = symbols_for(table)
    constants = constant_values(table, symbols, exact=True)
    for c in table["constants"]:
        if c.get("kind") == "root":
            value = constants[c["name"]]
            if value.degree() <= 2:
                raise ArithmeticError("A rational or quadratic was left as an indexed root")
            if "isolating_interval" in c:
                lo, hi = (A(v) for v in c["isolating_interval"])
                if (value - lo).sign() <= 0 or (hi - value).sign() <= 0:
                    raise ArithmeticError("Wrong root interval")

    scalar = scalar_reader(symbols, constants, exact=True)
    if len(table["vertices"]) != len(expected):
        raise ArithmeticError("Incomplete vertex table")
    for i, (item, point) in enumerate(zip(table["vertices"], expected)):
        triple = tuple(map(scalar, item["coordinates"]))
        if item["label"] != i or tuple(point) != triple:
            raise ArithmeticError(f"Coordinate identity failed at Swift vertex {i}")


def generate(faces, body):
    """Build a unit-edge Atlas-style table in the original Swift label order."""
    from srp.exact.roots import parse as parse_exact

    from .frames import present_in_frame

    if "coordinates" in body:
        rows = [tuple(map(parse_exact, p)) for p in body["coordinates"]]
        source = "swift"
    else:
        from .boxes import implicit_table, recover

        rows, model = recover(faces, body)
        if rows is None:
            table = implicit_table(model)
            table["source"] = "isolated"
            table["certificate"] = {
                key: model[key]
                for key in ("norm", "displacement", "inner_center", "inner_radius")
            }
            return table
        source = "recognized"

    # The decision certifies unit edges. Check the scale independently on
    # a reference edge to catch mistakes when importing the Cartesian data.
    i, j = faces[0][:2]
    diffs = [a - b for a, b in zip(rows[i], rows[j])]
    squares = sorted([x * x for x in diffs], key=lambda x: x.degree())
    if squares[0] + squares[1] != 1 - squares[2]:
        raise ArithmeticError("Nonunit reference edge")
    table = present_in_frame(rows, faces)
    table.update(exact=True, unit_edge=True, vertex_count=len(rows), source=source)
    verify_explicit(table, rows)
    return table


def compute(job):
    metadata, faces, body, path = job
    table = dict(metadata, **generate(faces, body))
    table["table_sha256"] = digest(table)
    if path:
        atomic(path, json.dumps(table, indent=2, allow_nan=False) + "\n")
    return table


def run(work, workers, verbose=False):
    """Reuse intact tables and put expensive new reconstructions first."""
    tables, pending = {}, []
    for job in work:
        old = cached(job)
        if old is None:
            pending.append(job)
        else:
            tables[old["identifier"]] = old
    workers = min(workers, len(pending))
    if verbose:
        print(
            f"{len(work)} realizations, {len(tables)} already processed, {workers} workers",
            file=sys.stderr,
            flush=True,
        )
    pending.sort(key=lambda j: ("coordinate_boxes" not in j.body, -len(j.body["vertex_order"])))
    start = monotonic()
    errors = []

    def record(name, result):
        try:
            tables[name] = result()
        except Exception as exc:
            if len(work) == 1:
                raise
            errors.append(f"{name} {type(exc).__name__} {exc}")
            print(errors[-1], file=sys.stderr, flush=True)
        done = len(tables) + len(errors)
        if verbose and (done % 50 == 0 or done == len(work)):
            print(
                f"{done}/{len(work)} in {monotonic() - start:.1f} s",
                file=sys.stderr,
                flush=True,
            )

    if workers == 1:
        for job in pending:
            record(job.metadata["identifier"], partial(compute, job))
    elif workers:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(compute, j): j.metadata["identifier"] for j in pending}
            for f in as_completed(futures):
                record(futures[f], f.result)
    if errors:
        raise ArithmeticError(
            f"{len(errors)} unsuccessful tables. First failure was {errors[0]}"
        )
    if len(tables) != len(work):
        raise ValueError("Duplicate realization identifiers")
    return tables


def prepare(folder, maps, resume):
    if not folder:
        return None
    spec = selection(maps)
    marker = folder / "selection.json"
    if resume:
        if not marker.is_file() or json.loads(marker.read_bytes()) != spec:
            raise ValueError("Resume needs the same selection, inputs and table format")
    else:
        if folder.exists() and (not folder.is_dir() or any(folder.iterdir())):
            raise ValueError(f"{folder} is not empty. Use --resume for the same selection.")
        folder.mkdir(parents=True, exist_ok=True)
        atomic(marker, json.dumps(spec, indent=2) + "\n")
    tables = folder / "tables"
    tables.mkdir(exist_ok=True)
    return tables


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="Swift run, results directory or decision JSON")
    p.add_argument(
        "--inputs",
        type=Path,
        help="corresponding original input file, Filter JSONL or directory",
    )
    p.add_argument(
        "--case", action="append", help="restrict to a map such as 4FDE37 (repeatable)"
    )
    p.add_argument(
        "--id", action="append", help="print a specific CASE-ID realization (repeatable)"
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
    p.add_argument(
        "--json", action="store_true", help="print the selected tables as a JSON array"
    )
    a = p.parse_args()
    if a.jobs < 1:
        p.error("--jobs must be positive")
    if a.resume and not a.out:
        p.error("--resume requires --out")
    if a.out and (a.id or a.json):
        p.error("--id and --json are for terminal output. Use --case with --out.")
    return a


def main():
    args = parse_args()
    if not __debug__:
        raise ValueError("Run Python with assertions enabled")
    maps = list(read_maps(args.source, args.inputs, args.case))
    folder = prepare(args.out, maps, args.resume)
    requested = set(args.id or ())
    work = []
    for m in maps:
        for b in m["realizations"]:
            key = identifier(m, b)
            if requested and key not in requested:
                continue
            work.append(table_job(m, b, folder))
    missing = requested - {job.metadata["identifier"] for job in work}
    if missing:
        raise ValueError(f"Unknown realization(s) {sorted(missing)}")
    result = run(work, args.jobs, verbose=bool(args.out) or len(work) > 20)
    if args.out:
        records = materialize(maps, result)
        summary = publish(args.out, records)
        print(
            f"{summary['maps']} maps, {summary['realizations']} realizations, "
            f"{summary['explicit']} explicit, {summary['joint']} jointly isolated"
        )
        print((args.out / "coordinates.html").resolve())
    elif args.json:
        print(
            json.dumps(
                [result[j.metadata["identifier"]] for j in work], indent=2, allow_nan=False
            )
        )
    else:
        for m in maps:
            if not m["realizations"] and not args.id:
                print(m["case"], "EMPTY")
            for b in m["realizations"]:
                t = result.get(identifier(m, b))
                if t:
                    print(render(t), end="\n\n")
