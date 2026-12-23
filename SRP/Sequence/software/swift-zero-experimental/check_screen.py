"""Check adding interval pruning to saved exact-only fold runs."""
import argparse
from collections import Counter
import json
from pathlib import Path

from solve_zero import ctx, folds, solve


def covers_all(order, tree):
    """An uncertain node retains every suffix. Otherwise verify every index."""
    stack = [(0,tree)]
    done = set()
    widths = []
    for i,(v,fan) in enumerate(order):
        widths.append(2 if i and len(set(fan)-done)==3 else 1)
        done.add(v)
    while stack:
        i,branch = stack.pop()
        if None in branch:
            continue
        if i == len(order) or set(branch) != set(range(widths[i])):
            return False
        stack.extend((i+1,node) for node in branch.values())
    return True


def check(record):
    if record["route"] != "folds" or record["interval_screen"]:
        raise ValueError("Expected an unscreened fold result")
    faces = record["faces"]
    order,_ = folds._schedule(faces)
    stats = Counter()
    tree = folds._screen(order,True,stats)
    if covers_all(order,tree):
        proof = "entire sign tree retained"
    else:
        replay = solve(faces)
        if any(replay[key] != record[key] for key in
               ("plan","status","proper_count","realizations","global_search_complete")):
            raise ArithmeticError("Screened result differs for "+record["case"])
        proof = "screened replay identical"
    return dict(case=record["case"], proof=proof, counts=dict(stats))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("results",type=Path,nargs="+")
    args = cli.parse_args()
    with ctx.workprec(192):
        rows = [check(json.loads(p.read_text())) for p in args.results]
    print(json.dumps(dict(counts=dict(Counter(r["proof"] for r in rows)),checks=rows),indent=2))


if __name__ == "__main__":
    main()
