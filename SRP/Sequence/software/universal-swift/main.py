"""Universal Swift. Find a minimum hinge marking and verify the entire realization set."""

import argparse
from hashlib import sha256
from itertools import islice
import json
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile
from time import monotonic

import hinges
import dispatch


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path)
    cli.add_argument("--out", type=Path)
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
    try:
        if args.input.is_dir():
            return catalogue(args)
        if args.jobs != 1:
            cli.error("--jobs is for directory inputs")
        rc, message = single(args)
        if message:
            print(message)
        return rc
    except (ValueError, OSError, ArithmeticError) as error:
        cli.error(str(error))


def single(args, batch=False):
    start = monotonic()
    if args.replay and args.out:
        raise ValueError("Replay does not write a new result")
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
    data = json.loads(raw)
    if isinstance(data, list):
        data = dict(faces=data)
    if not isinstance(data, dict) or "faces" not in data:
        raise ValueError("Expected a face list or object containing faces")
    faces = data["faces"]
    plan = hinges.classify(faces)
    digest = sha256(repr((-1, tuple(map(tuple, faces)))).encode()).hexdigest()
    if data.get("candidate_id", digest) != digest:
        raise ValueError("Candidate ID disagrees with the face list")
    n = max(map(len, faces))
    case = next(
        (data[k] for k in ("case", f"{n}FDE", f"{n}FE", f"{n}F", f"{n}C") if k in data), None
    )
    identity = dict(
        schema="universal-swift-v1",
        case=case,
        candidate_id=digest,
        input_sha256=sha256(raw).hexdigest(),
        k=plan["k"],
        marking=plan,
        unit_edge_length=1,
        input_labels=sorted(set().union(*faces), key=lambda v: (type(v) is str, v)),
    )
    try:
        if args.replay:
            saved = json.loads(args.replay.read_bytes())
            if saved.get("status") not in ("EMPTY", "COMPLETE") or any(
                saved.get(key) != v for key, v in identity.items()
            ):
                raise ValueError("Expected a complete decision for this input")
        proof_schema = saved.get("engine_schema") if args.replay else None
        if batch and not args.plan and dispatch.needs_isolation(faces, identity, proof_schema):
            # The older geometry libraries bind their native module globally.
            import subprocess

            dest = ["--replay", args.replay] if args.replay else ["--out", args.out]
            proc = subprocess.run(
                [sys.executable, "-B", __file__, args.input, *dest], text=True, capture_output=True
            )
            if proc.returncode and not (not args.replay and args.out.is_file()):
                raise ValueError(proc.stderr)
            return proc.returncode, proc.stdout.strip()
        result = (
            identity
            if args.plan
            else dispatch.solve(
                faces,
                identity,
                bool(args.replay),
                saved.get("engine_schema") if args.replay else None,
            )
        )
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
            return 0, f"{case or digest} MATCH {result['status']} {result['proper_count']}"
        if not args.plan:
            result["elapsed_seconds"] = monotonic() - start
    except (ArithmeticError, ValueError, OSError) as error:
        raise ValueError(f"{case or digest} {error}") from error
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
    message = f"{case or digest} {result['status']} {result['proper_count']}" if args.out else ""
    return (0 if result["global_search_complete"] else 2), message


def _chunk(chunk):
    import signed_one

    with signed_one.solve_three.shared.share_tables():
        for args in chunk:
            started = monotonic()
            try:
                rc, message = single(args, True)
            except (OSError, ValueError, ArithmeticError) as error:
                yield 1, dict(file=args.input.name, error=str(error))
            else:
                yield (
                    rc,
                    dict(
                        file=args.input.name, message=message, elapsed_seconds=monotonic() - started
                    ),
                )


def _worker(chunk):
    failures = 0
    for rc, info in _chunk(chunk):
        failures += int(rc != 0)
        print(json.dumps(dict(info, rc=rc)), flush=True)
    return failures


def catalogue(args):
    from concurrent.futures import ProcessPoolExecutor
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
    import signed_one

    signed_one.solve_three.shared.build()
    n = min(args.jobs, len(tasks))
    if n == 1:
        failures = _worker(tasks)
    else:
        with ProcessPoolExecutor(max_workers=n, mp_context=get_context("spawn")) as pool:
            failures = sum(pool.map(_worker, [tasks[i::n] for i in range(n)]))
    print(json.dumps(dict(inputs=len(tasks), unfinished=failures)))
    return 2 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
