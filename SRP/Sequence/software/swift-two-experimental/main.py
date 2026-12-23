"""Run Swift Two's interval walk on a single closed sphere."""

import argparse
from hashlib import sha256
from itertools import islice
import json
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile
from time import monotonic

import walk_two
import hinge_solver


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path)
    cli.add_argument("--out", type=Path)
    cli.add_argument("--row", type=int, help="one-based row in a JSONL catalogue")
    cli.add_argument(
        "--nodes",
        type=int,
        default=3000000,
        help="bound on search nodes plus bisections (spatial engine: visits per walk), 0 for no bound",
    )
    cli.add_argument(
        "--engine",
        choices=["hinges", "refined", "spatial"],
        help="refined signed intervals (default), original hinges or spatial walk",
    )
    cli.add_argument("--walks", type=int, help="number of starts for the spatial walk")
    cli.add_argument("--offset", type=int, help="zero-based starting index for the spatial walk")
    cli.add_argument("--trace", action="store_true")
    cli.add_argument("--replay", type=Path, help="rerun the closing walk in a saved decision")
    args = cli.parse_args()
    old_options = args.walks is not None or args.offset is not None
    if args.engine in ("hinges", "refined") and old_options:
        cli.error("The signed interval engine uses a single start")
    if args.replay and args.out:
        cli.error("Replay does not write a new result")
    if args.out is not None and args.out.exists():
        cli.error("Output already exists")
    if args.row is not None and args.row < 1:
        cli.error("--row is one-based")
    with args.input.open("rb") as source:
        raw = (
            source.read()
            if args.row is None
            else next(islice(source, args.row - 1, args.row), None)
        )
    if not raw:
        cli.error("Missing input or selected row")
    if args.row is not None:
        # Filter's row digest omits the JSONL line terminator.
        raw = raw.rstrip(b"\r\n")
    data = json.loads(raw)
    if isinstance(data, list):
        data = dict(faces=data)
    faces = data["faces"]
    digest = sha256(repr((-1, tuple(map(tuple, faces)))).encode()).hexdigest()
    if data.get("candidate_id", digest) != digest:
        cli.error("Candidate ID disagrees with the face list")
    n = max(map(len, faces))
    case = next(
        (data[k] for k in ("case", f"{n}FDE", f"{n}FE", f"{n}F", f"{n}C") if k in data), None
    )
    start = monotonic()
    try:
        if args.replay:
            saved = json.loads(args.replay.read_bytes())
            if saved["candidate_id"] != digest:
                cli.error("Replay candidate does not match the supplied faces")
            if saved["schema"] in (hinge_solver.SCHEMA, hinge_solver.REFINED):
                hinge_solver.replay(faces, saved)
            else:
                walk_two.replay(faces, saved)
            print(case or digest, "MATCH", saved["status"], saved["proper_count"])
            return 0
        trace = (
            (lambda rec: print(json.dumps(rec), file=sys.stderr, flush=True))
            if args.trace
            else None
        )
        if old_options or args.engine == "spatial":
            result = walk_two.solve(
                faces,
                nodes=args.nodes,
                walks=args.walks if args.walks is not None else 7,
                offset=args.offset or 0,
                trace=trace,
            )
        else:
            result = hinge_solver.solve(
                faces, nodes=args.nodes, trace=trace, refined=args.engine != "hinges"
            )
    except (ArithmeticError, ValueError, AssertionError) as error:
        cli.error(str(error))
    result.update(
        candidate_id=digest,
        case=case,
        input_sha256=sha256(raw).hexdigest(),
        elapsed_seconds=monotonic() - start,
    )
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
        print(case or digest, result["status"], result["proper_count"])
    return 0 if result["global_search_complete"] else 2


if __name__ == "__main__":
    sys.exit(main())
