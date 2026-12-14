"""Reproducible stratified sample of grouped pass Z face inventories.

Each cell is sampled by minimizing a seeded SHA-256 key. This gives every
inventory in that cell the same chance under a random ordering. No search
timing, collar, or previous classification enters the draw. The optional
32-cell screen is a descriptive annotation applied after selection.
"""
import argparse
from bisect import bisect_left
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[1]))
from face_budgets import inventories

V_LIMITS = (24, 36, 48, 60)
P_LIMITS = (0, 3, 8, 11, 12)
SEED = "z-128-v1"


def priority(group, seed):
    return sha256(f"{seed} {group}".encode("ascii")).hexdigest()


def imbalance(group):
    # Balance corner counts of the three free face kinds at fixed V and P.
    _, _, t, r, u = group
    a, b, c = 3*t, 4*r, 4*u
    return (a-b)**2 + (a-c)**2 + (b-c)**2


def draw(seed=SEED, screen=None):
    groups = sorted((v, p, t, r, a+z) for v, (t, r, a, z, p) in inventories() if z == 2)
    size = len(groups)
    if size != 59116 or len(set(groups)) != size:
        raise ValueError("unexpected grouped inventory domain")
    cells = defaultdict(list)
    for group in groups:
        v, p = group[:2]
        cells[bisect_left(V_LIMITS, v), bisect_left(P_LIMITS, p)].append(group)
    selected = [(key, min(pool, key=lambda x: priority(x, seed))) for key, pool in sorted(cells.items())]
    stress = [min((x for x in groups if x[:2] == key), key=imbalance) for key in [(36,6),(60,12)]]
    excluded = None
    if screen and screen.is_file():
        previous = json.loads(screen.read_text())
        excluded = set(map(tuple, previous["excluded_groups"]))
        if (previous["fold_bins"] != 32 or not previous["coverage_complete"]
                or previous["groups_tested"] != size or not excluded.issubset(groups)
                or len(excluded) != previous["excluded"]):
            raise ValueError("incompatible screening report")

    def row(name, value, pool):
        v,p,t,r,u = value
        return dict(id=name, V=v,P=p,T=t,R=r,U=u, group=value, budget=[t,r,u,p],
                    population=len(pool), weight=len(pool)/size,
                    passed_32_screen=None if excluded is None else value not in excluded)

    sample = []
    for n, ((i,j), value) in enumerate(selected, 1):
        pool = cells[i,j]
        info = row(f"s{n:02}", value, pool)
        info.update(V_band=[V_LIMITS[i-1]+1 if i else 4, V_LIMITS[i]],
                    P_band=[P_LIMITS[j-1]+1 if j else 0, P_LIMITS[j]],
                    priority=priority(value,seed),
                    cell_passed_32=None if excluded is None else sum(x not in excluded for x in pool))
        sample.append(info)
    return dict(seed=seed, population=size, group_order="V,P,T,R,U", budget_order="T,R,U,P",
                definition_U="A+Z, with Z at least two",
                passed_32_screen=None if excluded is None else size-len(excluded),
                sampling="One minimum seeded SHA-256 key in every nonempty V by P band",
                warning="One draw per cell cannot measure within-cell variance. Censored jobs are lower bounds.",
                samples=sample, stress=[row(f"x{n:02}", x, []) for n,x in enumerate(stress,1)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", default=SEED)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--screen", type=Path,
                        default=HERE.parents[3]/"output/z-universal/global-budget-edges.json")
    parser.add_argument("--repeat-pilot", action="store_true", help="reconstruct the 64-group whole_pass.py pilot")
    args = parser.parse_args()
    if args.repeat_pilot:
        from whole_pass import partition
        selected = partition(60,64)
        plan=dict(population=59116, group_order='V,P,T,R,U', sampling='whole_pass.partition(60,64)',
                  controls=[], stress=[], samples=[
                      dict(id=f'p{i:02}', group=g) for i,g in enumerate(selected,1)])
    else:
        plan=draw(args.seed,args.screen)
    text = json.dumps(plan, indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text+"\n")
    else:
        print(text)
