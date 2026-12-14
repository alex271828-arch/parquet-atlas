"""Exclude repeated rectangle incidences and high costs at d = 2."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "comparison"))
import shared_growth as g
from global_collar_menu import angular_rings
from collars import diagram
from implicit_profiles import charge

ANGLE = dict(zip("3456", (60, 90, 108, 120)))


def cost(w):
    return charge(w) if "4" in w else 0


def allowed():
    for n in (3, 4, 5):
        for t in product(ANGLE, repeat=n):
            w = "".join(t)
            a = tuple(ANGLE[x] for x in t)
            if not 2 * max(a) < sum(a) < 360:
                continue
            if ("4" in w and charge(w) <= 4) or charge(w) == 0 or w == "33333":
                yield a


def menu(bins):
    stars = tuple(allowed())
    rings = []
    for _, r in angular_rings("PRTAZ", stars):
        h = sum((360-sum(w)-12*w.count(108))//30 for w in r if 90 in w)
        if h <= 4:
            rings.append(r)
    rings.sort(key=lambda r: -len(r))
    d, _ = diagram(rings, bins, sum(len(r) == 5 for r in rings))
    rows = g.pack(d)
    return rows, dict(stars=len(stars), collars=len(rings), surviving=len(rows),
                      rectangles=sum(tier(r) < 3 for r in rows))


def tier(row):
    a = row["fans"]
    if a[0][0] != "4":
        return 3
    if any(w.count("4") >= 3 for w in a):
        return 0
    return 1 if max(map(cost, a)) > 1 else 2


def flank(row):
    a = row["fans"]
    return (a[0][0] == "4" and any(w in ("4344", "4443") for w in a)
            and sum(map(cost, a)) == 1)


def verify(folder):
    bins = 128
    raw, stats = menu(bins)
    stats["excluded_flanks"] = [r["fans"] for r in raw if flank(r)]
    rows = sorted((r for r in raw if not flank(r)), key=tier)
    counts = Counter(map(tier, rows))
    n = counts[0] + counts[1]
    # The format includes an inventory header. The worker discards it
    # and inserts the two actual quotas before visiting any root.
    job = dict(inventory=dict(Z=2, P=10), histogram=(4, 0, 0), rows=rows, roots=n)
    table, worker = folder / "table", folder / "verify"
    _, roots = g.write_table(table, [job], bins, bins)
    if len(roots) != n:
        raise ValueError("missing roots")
    subprocess.run(["c++", "-O3", "-std=c++17", HERE / "screen.cpp", "-o", worker], check=True)
    run = subprocess.run([worker, table, "0", str(n-1), "500000", "-"],
                         capture_output=True, text=True, check=True)
    parsed = [list(map(int, line.split())) for line in run.stdout.splitlines()]
    if [t[0] for t in parsed] != list(range(n)):
        raise ArithmeticError("missing verdict")
    records = []
    for i, nodes, closed, stopped in parsed:
        if closed or stopped or nodes < 1:
            raise ArithmeticError(("unresolved root", roots[i], closed, stopped))
        records.append(dict(fans=roots[i]["fans"], nodes=nodes, closed=closed, stopped=stopped))
    stats.update(triple=counts[0], higher=counts[1], nodes=sum(t[1] for t in parsed),
                 closed=sum(t[2] for t in parsed), stopped=sum(t[3] for t in parsed))
    return stats, records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        summary, proof = verify(Path(temp))
    print(json.dumps(summary, indent=2))
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        data = dict(summary=summary, roots=proof)
        (args.output / "screen.json").write_text(json.dumps(data, indent=2) + "\n")
