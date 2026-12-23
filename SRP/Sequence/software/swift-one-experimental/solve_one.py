"""Solve one k=1 polyhedral sphere with a single complete Swift walk."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile
from time import monotonic

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE/"engine-v77.2"))
os.environ["PDE_ENGINE_VENDOR"] = str(HERE/"vendor")

from flint import ctx
import runtime
import spanning_one
import symbolic_plan
from one_cover import solve_seed, FamilyFound
from one_geometry import Bank


def solve(data, *, depth=2, progress=lambda *parts: None):
    """No time limit or OPEN verdict. Exceptions never count as exclusions."""
    start = monotonic()
    if type(depth) is not int or depth < 0:
        raise ValueError("Expected a nonnegative interval depth")
    labels, faces = runtime.normalize(data)
    raw = data["faces"] if isinstance(data, dict) else data
    case = None
    if isinstance(data, dict):
        n = max(map(len, faces))
        case = next((data[k] for k in ("case",f"{n}FDE",f"{n}FE",f"{n}F",f"{n}C") if k in data), None)
    fingerprint = sha256(repr((-1, tuple(map(tuple, raw)))).encode("utf-8")).hexdigest()
    if isinstance(data, dict) and data.get("candidate_id",fingerprint) != fingerprint:
        raise ValueError("Candidate ID disagrees with input faces")
    bank = Bank(faces)
    safe, plan = spanning_one.choose(faces)
    report = dict(schema="swift-one-experiment-v1", case=case, candidate_id=fingerprint,
                  faces=faces, input_labels=labels, k=1, unit_edge_length=1,
                  plan=plan, interval_depth=depth, branches=[])
    with ctx.workprec(192):
        if safe is None:
            progress("finite", len(plan["steps"]))
            leaves = 0
            for p, word in spanning_one.finite_poses(faces,plan):
                bank.add(p)
                leaves += 1
            report.update(route="finite", finite_leaves=leaves)
        else:
            if plan["hinge"]["kind"] != "hinge":
                raise ValueError("Expected a positive-radius side hinge")
            seeds, coverage = symbolic_plan.seed_poses(faces, safe)
            if not coverage["complete"] or len(seeds) != coverage["finite_seed_count"]:
                raise ArithmeticError("Incomplete finite prefix")
            report.update(route="one_circle", seed_coverage=coverage)
            for i,(seed,word) in enumerate(seeds):
                progress("seed",i+1,len(seeds))
                row = solve_seed(faces,plan,seed,bank,depth,progress)
                report["branches"].append(dict(row, seed_word=word, seed=runtime.pack(seed)))
    report.update(bank.result())
    report.update(status="COMPLETE" if report["proper_count"] else "EMPTY",
                  global_search_complete=True, elapsed_seconds=monotonic()-start)
    return report


def load_input(path, row):
    if row is None:
        return json.loads(path.read_bytes())
    if row < 1:
        raise ValueError("--row is one-based")
    with path.open("rb") as source:
        for i,line in enumerate(source,1):
            if i == row:
                return json.loads(line)
    raise ValueError("Selected row is outside the input")


def write_result(result, target):
    text = json.dumps(result, indent=2, allow_nan=False)+"\n"
    if target is None:
        print(text,end="")
        return
    target.parent.mkdir(parents=True,exist_ok=True)
    with NamedTemporaryFile(mode="w",dir=target.parent,delete=False) as tmp:
        tmp.write(text)
    try:
        # Link atomically. An existing file may be an earlier proof or the input.
        os.link(tmp.name,target)
    finally:
        os.unlink(tmp.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path,help="Face-list JSON or Census/Filter JSONL")
    parser.add_argument("--row",type=int,help="one-based JSONL row")
    parser.add_argument("--out",type=Path,help="new JSON file, default stdout")
    parser.add_argument("--depth",type=int,default=2,help="initial Arb subdivision depth (default 2)")
    parser.add_argument("--exact-only",action="store_true",help="omit angular and parameter interval pruning")
    parser.add_argument("--trace",action="store_true",help="show walk progress on stderr")
    args = parser.parse_args()
    if args.out is not None and args.out.exists():
        parser.error("Output already exists")
    def progress(*parts):
        if args.trace:
            print(*parts,file=sys.stderr,flush=True)
    try:
        data = load_input(args.input,args.row)
        result = solve(data,depth=0 if args.exact_only else args.depth,progress=progress)
        write_result(result,args.out)
    except (FamilyFound, ValueError, ArithmeticError, runtime.Unresolved) as exc:
        print("Unfinished:",exc,file=sys.stderr)
        return 2
    if args.out is not None:
        print(result["case"] or result["candidate_id"], result["status"],
              result["proper_count"], f'{result["elapsed_seconds"]:.3f}s')
    return 0


if __name__ == "__main__":
    sys.exit(main())
