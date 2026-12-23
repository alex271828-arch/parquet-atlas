"""Solve every k=0 row of selected FDE catalogues, serially in one process."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from solve_zero import is_zero, solve, write_result
from pass_input import record, select


def free_marking(faces):
    """Independent check of zero seeds directly on the edge set."""
    incident = {}
    for face in faces:
        for i,v in enumerate(face):
            edge = tuple(sorted((face[i-1], v)))
            for w in edge:
                incident.setdefault(w,set()).add(edge)
    pending = set().union(*incident.values())
    while pending:
        count = len(pending)
        for star in incident.values():
            if len(star & pending) <= 3:
                pending.difference_update(star)
        if len(pending) == count:
            return False
    return True


def catalogue(path, legacy=False):
    if legacy:
        data = path.read_bytes()
        rows = [record(line, 5, "5FDE", i) for i,line in enumerate(data.splitlines(),1)]
        if len({r["candidate_id"] for r in rows}) != len(rows):
            raise ValueError("Duplicate Pass 5 row")
        selection = dict(pass_number=5, source="historical Filter 1.1", count=len(rows),
                         index_id=sha256(data).hexdigest())
    else:
        rows, selection = select(int(path.stem[:-3]),path,stage="FDE")
    selected = []
    for row in rows:
        data = json.loads(row["raw"])
        zero = is_zero(data["faces"])
        if zero != free_marking(data["faces"]):
            raise ArithmeticError("Core deletion and marking disagree for "+row["case"])
        if zero:
            selected.append(data)
    return selection, selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogues",nargs="*",type=Path,help="published Filter 2.0 FDE files")
    parser.add_argument("--legacy-five",type=Path,help="separate Filter 1.1 Pass 5 JSONL")
    parser.add_argument("--out",type=Path,required=True,help="directory for new result files")
    parser.add_argument("--face-walk",action="store_true",help="try the chord walk before folds")
    parser.add_argument("--exact-only",action="store_true",help="skip the construction interval screen")
    args = parser.parse_args()
    sources = [(p,False) for p in args.catalogues]
    if args.legacy_five:
        sources.append((args.legacy_five,True))
    if not sources:
        parser.error("Supply at least one catalogue")
    for path, legacy in sources:
        selection, maps = catalogue(path,legacy)
        n = selection["pass_number"]
        print(f"Pass {n} selected {len(maps)} of {selection['count']}",flush=True)
        records = []
        for data in maps:
            case = data[f"{n}FDE"]
            target = args.out/"results"/(case+".json")
            if target.exists():
                raise FileExistsError(target)
            result = solve(data,face_walk=args.face_walk,intervals=not args.exact_only)
            if result["case"] != case:
                raise ValueError("Unexpected case identifier")
            write_result(result,target)
            print(case,result["status"],result["proper_count"],
                  f'{result["elapsed_seconds"]:.3f}s',flush=True)
            records.append({k:result[k] for k in
                            ("case","candidate_id","status","proper_count","route","elapsed_seconds")})
        write_result(dict(selection=selection, marking_cross_check=True, k_zero=len(maps),
                          decisions=records), args.out/f"pass-{n:02d}.json")


if __name__ == "__main__":
    main()
