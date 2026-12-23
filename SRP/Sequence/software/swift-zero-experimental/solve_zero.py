"""Resolve a positive-defect k=0 sphere by finite constructions."""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path
import sys
from time import monotonic

# Use the same vendored arithmetic, proof predicates and JSON I/O as Swift One.
ONE = Path(__file__).resolve().parent.parent / "swift-one-experimental"
sys.path.insert(0, str(ONE))
from solve_one import load_input, write_result
from flint import ctx
import runtime
import spanning_one
from zero_geometry import Bank
import zero_walk
import folds


def is_zero(faces):
    """Validate the surface and check that free marking exhausts the edges."""
    adj, _ = spanning_one._surface(faces)
    return not spanning_one._core(adj, adj)


def solve(data, *, face_walk=False, intervals=True, progress=lambda *parts: None):
    start = monotonic()
    labels, faces = runtime.normalize(data)
    if not is_zero(faces):
        raise ValueError("Expected k=0 under hinge marking")
    raw = data["faces"] if isinstance(data,dict) else data
    fingerprint = sha256(repr((-1, tuple(map(tuple,raw)))).encode()).hexdigest()
    case = None
    if isinstance(data,dict):
        if data.get("candidate_id", fingerprint) != fingerprint:
            raise ValueError("Candidate ID disagrees with input faces")
        n = max(map(len,faces))
        case = next((data[key] for key in ("case",f"{n}FDE",f"{n}FE",f"{n}F",f"{n}C")
                     if key in data), None)

    stats = Counter()
    with ctx.workprec(192):
        bank = Bank(faces)
        plan = zero_walk.plan_walk(faces) if face_walk else None
        if plan is None:
            route = "folds"
            plan = folds.plan(faces)
            progress(route, "stars", len(plan["steps"]), "binary", plan["binary_steps"])
            placements = folds.poses(faces, one_hand=True, stats=stats, intervals=intervals)
        else:
            route = "face_walk"
            progress(route, "base", plan["base_face"], "lifts", plan["binary_steps"])
            placements = zero_walk.poses(faces, plan, intervals, stats)
        for points in placements:
            stats["exact_leaves"] += 1
            progress("exact leaf", stats["exact_leaves"])
            if bank.add(points):
                stats["admissible_leaves"] += 1
        result = bank.result()

    return dict(schema="swift-zero-experiment-v1", case=case, candidate_id=fingerprint,
                faces=faces, input_labels=labels, k=0, unit_edge_length=1,
                route=route, plan=plan, interval_screen=intervals,
                counts=dict(stats), **result, global_search_complete=True,
                status="COMPLETE" if result["proper_count"] else "EMPTY",
                elapsed_seconds=monotonic()-start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Face-list JSON or Census/Filter JSONL")
    parser.add_argument("--row", type=int, help="one-based JSONL row")
    parser.add_argument("--out", type=Path, help="new JSON file, default stdout")
    parser.add_argument("--face-walk", action="store_true", help="try the chord walk before folds")
    parser.add_argument("--exact-only", action="store_true", help="skip the construction interval screen")
    parser.add_argument("--trace", action="store_true", help="report progress on stderr")
    args = parser.parse_args()
    if args.out is not None and args.out.exists():
        parser.error("Output already exists")

    def progress(*parts):
        if args.trace:
            print(*parts, file=sys.stderr, flush=True)

    try:
        result = solve(load_input(args.input,args.row), face_walk=args.face_walk,
                       intervals=not args.exact_only,
                       progress=progress)
        write_result(result, args.out)
    except (ValueError, ArithmeticError, runtime.Unresolved, OSError) as exc:
        print("Unfinished:", exc, file=sys.stderr)
        return 2
    if args.out is not None:
        print(result["case"] or result["candidate_id"], result["status"],
              result["proper_count"], f'{result["elapsed_seconds"]:.3f}s')
    return 0


if __name__ == "__main__":
    sys.exit(main())
