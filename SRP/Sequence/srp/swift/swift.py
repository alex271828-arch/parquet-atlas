"""Universal Swift. Find a minimum hinge marking and verify the entire realization set."""

import argparse
import atexit
import json
import os
from contextlib import ExitStack
from enum import Enum
from functools import cache
from hashlib import sha256
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import monotonic

from srp.maps import Map

from .hinges import Surface, Unresolved


class Route(Enum):
    FOLDS = "zero"
    ANGLE = "angle"
    SIGNED = "signed"
    UNSUPPORTED = "open"


def plan(surface: Surface):
    m = surface.source
    marking = surface.marking()
    return dict(
        schema="universal-swift-v1",
        case=m.case,
        candidate_id=m.candidate_id,
        input_sha256=m.input_sha256,
        k=marking["k"],
        marking=marking,
        unit_edge_length=1,
        input_labels=list(m.labels),
    )


def route(m: Map, k: int) -> Route:
    if k == 0:
        return Route.FOLDS
    if k == 1 and (max(map(len, m.cycles)) > 5 or len(m.labels) > 63):
        return Route.ANGLE
    if k in (1, 2, 3):
        return Route.SIGNED
    return Route.UNSUPPORTED


def _search(surface, method, marking, reference):
    """Load only the selected search. Replay uses ungrouped signed projections."""
    if method is Route.FOLDS:
        from .zero import solve

        return solve(surface)
    if method is Route.ANGLE:
        from .angle import solve

        return solve(surface)
    if method is Route.SIGNED:
        k = marking["k"]
        seed = None
        if k == 1:
            seed = [surface.source.labels.index(v) for v in marking["seeds"][0]]
        return _signed_solver()(surface, k, seed, reference=reference)
    return _open("No engine for this hinge count")


def _open(reason):
    return dict(
        status="OPEN",
        global_search_complete=False,
        proper_count=None,
        realizations=[],
        reason=reason,
    )


def decide(surface: Surface, identity: dict, *, reference=False):
    """Require exhaustive coverage and admissible witnesses before publication."""
    k = identity["k"]
    method = route(surface.source, k)
    try:
        body = _search(surface, method, identity["marking"], reference)
    except Unresolved as exc:
        method = Route.UNSUPPORTED
        body = _open(str(exc))
    status = body.pop("status")
    complete = body.pop("global_search_complete")
    items = body.pop("realizations")
    count = body.pop("proper_count")
    if status not in ("COMPLETE", "EMPTY", "OPEN") or complete is not (status != "OPEN"):
        raise ArithmeticError("Inconsistent coverage flag")
    if complete:
        if type(count) is not int or count != len(items) or (not count) != (status == "EMPTY"):
            raise ArithmeticError("Inconsistent class count")
    elif items or count is not None:
        raise ArithmeticError("An incomplete search cannot certify a class count")
    order = list(range(surface.n))
    for r in items:
        if (
            r["proper_embedding"] is not True
            or r["kernel_nonempty"] is not True
            or r["vertex_order"] != order
            or ("coordinates" in r) == ("coordinate_boxes" in r)
        ):
            raise ArithmeticError("Missing embedding, kernel or coordinate witness")
    # All searches emit witnesses in discovery order. Zero's published IDs
    # count discoveries. Interval IDs count rows in the stable display order.
    numbered = sorted(enumerate(items, 1), key=lambda pair: len(pair[1]["interior_vertices"]))
    items = [
        dict(record, id=discovery if k == 0 else row)
        for row, (discovery, record) in enumerate(numbered, 1)
    ]
    return _record(identity, method, status, complete, count, items, body)


# The v1 record is shared with Coordinates and compared in full on replay.
# These strings identify the encoded proof, never a module to import.
SCHEMAS = {
    (Route.FOLDS, 0): "swift-zero-experiment-v1",
    (Route.ANGLE, 1): "swift-one-interval-v1",
    (Route.SIGNED, 1): "swift-one-signed-interval-v1",
    (Route.SIGNED, 2): "swift-two-signed-interval-v3",
    (Route.SIGNED, 3): "swift-three-signed-interval-v2",
}


def _record(identity, method, status, complete, count, items, body):
    k = identity["k"]
    schema = None if method is Route.UNSUPPORTED else SCHEMAS[method, k]
    if method is Route.ANGLE:
        # Both digests refer to the same walk program. The full-circle
        # search has no extra input equations or forbidden distances.
        body.update(equations=[], excluded_distances=[])
        if complete:
            proof = body["certificate"]
            proof["kernel_sha256"] = proof["program_sha256"]
    engine = ("zero", "one", "two", "three")[k] if k <= 3 else None
    reason = body.pop("reason", "finite construction exhausted")
    result = dict(
        identity,
        engine=engine,
        engine_schema=schema,
        status=status,
        global_search_complete=complete,
        proper_count=count,
        realizations=items,
        reason=reason,
    )
    if k == 0:
        result["certificate"] = body
    else:
        result["certificate"] = body.pop("certificate", {})
        result["details"] = body
    return result


# Input and result catalogues.


def survivors(root, selection):
    """Check each stage's accounting before consuming any FDE map in its pass."""
    numbers = range(3, 12) if selection == "all" else (int(selection),)
    seen = set()
    census = None
    for n in numbers:
        key = f"pass-{n:02d}"
        folder = root if root.name == key else root / key
        summary = json.loads((folder / "summary.json").read_bytes())
        if census is None:
            census = summary["census_run_id"]
        if (
            not census
            or summary["census_run_id"] != census
            or summary["complete"] is not True
            or summary["pass_number"] != n
            or summary["completed_through"] != "FDE"
        ):
            raise ValueError(f"{key} incomplete or from a different Census run")
        count = summary["stages"]["F"]["parents"]
        for stage in ("F", "FE", "FDE"):
            stem = f"{n}{stage}"
            receipt = json.loads((folder / f"{stem}.json").read_bytes())
            if (
                receipt["stage"] != stage
                or receipt["published"] is not True
                or receipt["parents"] != count
                or receipt["processed"] != count
                or receipt["retained"] + receipt["excluded"] != count
                or sum(receipt["reasons"].values()) != count
                or any(receipt[k] != v for k, v in summary["stages"][stage].items())
            ):
                raise ValueError(f"Inconsistent Filter receipt for {stem}")
            count = receipt["retained"]
        stem = f"{n}FDE"
        data = (folder / f"{stem}.jsonl").read_bytes()
        rows = data.splitlines()
        if len(rows) != count or sha256(data).hexdigest() != receipt["sha256"]:
            raise ValueError(f"Missing or changed rows in {stem}")
        for i, row in enumerate(rows, 1):
            m = Map.read(row)
            label = f"{stem}{i}"
            fields = json.loads(row)
            if (
                m.case != label
                or fields[stem] != label
                or max(map(len, m.cycles)) != n
                or fields["candidate_id"] != m.candidate_id
                or m.candidate_id in seen
            ):
                raise ValueError(f"Incorrect or duplicate map at {label}")
            seen.add(m.candidate_id)
            yield m, row


def stage_inputs(root, selection, run):
    # Validate all selected passes before creating a run. A manifest lets
    # Coordinates detect even a paired deletion of an input and a result.
    items = list(survivors(root, selection))
    if not items:
        raise ValueError("Empty Filter selection")
    run.mkdir(parents=True, exist_ok=False)
    folder = run / "inputs"
    folder.mkdir()
    manifest = []
    for m, row in items:
        (folder / f"{m.case}.json").write_bytes(row)
        manifest.append(dict(case=m.case, candidate_id=m.candidate_id, input_sha256=m.input_sha256))
    (run / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return folder


def seal(run):
    """Record the complete set of decisions for downstream integrity checks."""
    with (run / "RESULTS.sha256").open("x") as stream:
        for path in sorted((run / "results").glob("*.json")):
            stream.write(f"{sha256(path.read_bytes()).hexdigest()}  {path.name}\n")


# Command line and parallel workers.


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path)
    cli.add_argument("--out", type=Path)
    cli.add_argument(
        "--pass",
        dest="selection",
        choices=["all", *map(str, range(3, 12))],
        metavar="N|all",
        help="read completed Filter passes and write a new Swift run",
    )
    cli.add_argument("--row", type=int, help="one-based row in a JSONL catalogue")
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--plan", action="store_true", help="return just the minimum marking")
    group.add_argument("--replay", type=Path, help="recompute and compare a complete decision")
    cli.add_argument(
        "--jobs", type=int, default=1, help="worker count for a directory of JSON inputs"
    )
    args = cli.parse_args()
    if not __debug__:
        cli.error("Keep assertions enabled")
    if args.out and args.replay:
        cli.error("Choose either replay or a new output")
    try:
        if args.selection:
            if args.row is not None or args.plan or args.replay or not args.out or args.jobs < 1:
                cli.error("--pass requires --out and a positive worker count for a new solve")
            args.input = stage_inputs(args.input, args.selection, args.out)
            args.out = args.out / "results"
        if args.input.is_dir():
            rc = catalogue(args)
            if args.selection and not rc:
                seal(args.out.parent)
            return rc
        if args.jobs != 1:
            cli.error("--jobs is for directory inputs")
        rc, message = single(args)
        if message:
            print(message)
        return rc
    except (ValueError, OSError, ArithmeticError, KeyError) as error:
        cli.error(str(error))


def single(args):
    start = monotonic()
    if args.out is not None and args.out.exists():
        raise ValueError("Output already exists")
    if args.row is not None and args.row < 1:
        raise ValueError("--row is one-based")
    with args.input.open("rb") as source:
        raw = (
            source.read()
            if args.row is None
            else next(islice(source, args.row - 1, args.row), None)
        )
    if not raw:
        raise ValueError("Missing input or selected row")
    if args.row is not None:
        # Filter's row digest omits the JSONL line terminator.
        raw = raw.rstrip(b"\r\n")
    m = Map.read(raw)
    surface = Surface(m)
    identity = plan(surface)
    name = m.case or m.candidate_id
    try:
        if args.replay:
            saved = json.loads(args.replay.read_bytes())
            if saved.get("status") not in ("EMPTY", "COMPLETE") or any(
                saved.get(key) != v for key, v in identity.items()
            ):
                raise ValueError("Expected a complete decision for this input")
        # Do not let a saved certificate select its own verification method.
        result = identity if args.plan else decide(surface, identity, reference=bool(args.replay))
        if args.replay:
            saved.pop("elapsed_seconds", None)
            fresh = json.loads(json.dumps(result, allow_nan=False))
            if json.dumps(saved, sort_keys=True) != json.dumps(fresh, sort_keys=True):
                raise ValueError(
                    "Replay mismatch in "
                    + ", ".join(
                        sorted(k for k in set(fresh) | set(saved) if fresh.get(k) != saved.get(k))
                    )
                )
            return 0, f"{name} MATCH {result['status']} {result['proper_count']}"
        if not args.plan:
            result["elapsed_seconds"] = monotonic() - start
    except (ArithmeticError, ValueError, OSError) as error:
        raise ValueError(f"{name} {error}") from error
    text = json.dumps(result, allow_nan=False, indent=2) + "\n"
    if args.out is None:
        print(text, end="")
    else:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(mode="w", dir=args.out.parent, delete=False) as tmp:
            tmp.write(text)
        try:
            os.link(tmp.name, args.out)
        finally:
            os.unlink(tmp.name)
    if args.plan:
        return 0, ""
    message = f"{name} {result['status']} {result['proper_count']}" if args.out else ""
    return (0 if result["global_search_complete"] else 2), message


_worker_stack = None


def _start_worker():
    global _worker_stack
    _worker_stack = ExitStack()
    atexit.register(_worker_stack.close)


@cache
def _signed_solver():
    """Share immutable vertex tables only after a worker encounters a signed map."""
    from .signed import share_tables, solve

    if _worker_stack is not None:
        _worker_stack.enter_context(share_tables())
    return solve


def _worker(args):
    started = monotonic()
    try:
        code, message = single(args)
        return dict(
            file=args.input.name, rc=code, message=message, elapsed_seconds=monotonic() - started
        )
    except (OSError, ValueError, ArithmeticError, KeyError) as exc:
        return dict(file=args.input.name, rc=1, error=str(exc))


def catalogue(args):
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from multiprocessing import get_context

    if args.jobs < 1 or args.row is not None or bool(args.replay) == bool(args.out):
        raise ValueError("Provide either --out or --replay and a positive worker count")
    files = sorted(args.input.glob("*.json"))
    if not files:
        raise ValueError("No JSON inputs")
    if args.out and args.out.exists():
        raise ValueError("Choose a new output directory")
    if args.replay and {p.name for p in args.replay.glob("*.json")} != {p.name for p in files}:
        raise ValueError("Replay expects exactly one result per input")
    tasks = [
        argparse.Namespace(
            input=f,
            plan=args.plan,
            row=None,
            out=args.out / f.name if args.out else None,
            replay=args.replay / f.name if args.replay else None,
        )
        for f in files
    ]
    # One task per map, so difficult maps do not stall a fixed batch.
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(
        max_workers=min(args.jobs, len(tasks)),
        mp_context=get_context("spawn"),
        initializer=None if args.plan else _start_worker,
    ) as pool:
        futures = [pool.submit(_worker, t) for t in tasks]
        failures = 0
        for job in as_completed(futures):
            report = job.result()
            failures += report["rc"] != 0
            print(json.dumps(report), flush=True)
    print(json.dumps(dict(inputs=len(tasks), unfinished=failures)))
    return 2 if failures else 0
