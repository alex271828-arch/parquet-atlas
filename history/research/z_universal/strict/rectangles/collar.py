"""Replay the isolated-rectangle lemma. No old collars or fold ranges as input."""
import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
STARS = "466 4335 4353 4533 4336 4363 4633 43333".split()


def forms(w):
    mirror = tuple(s[0] + s[:0:-1] for s in reversed(w))
    for v in (w, mirror):
        for i in range(4):
            yield v[i:] + v[:i]


def census():
    for w in product(STARS, repeat=4):
        if w != min(forms(w)):
            continue
        edges = [(a[1], b[-1]) for a, b in zip(w, w[1:] + w[:1])]
        if any((a == "5") != (b == "5") for a, b in edges):
            continue
        marks = edges.count(("6", "6"))
        if marks <= 1:
            yield w, marks


def side_stars():
    """Stars at S across a side UV of R with four 43333 corners.

    The first sector faces UV. Ray zero is SU. Both legs of a triangle
    are off pentagons, and we may exchange U and V. For a trapezoid the
    other ray is on the short base and may border a pentagon.
    """
    for n in (3, 4, 5):
        for sectors in product("356", repeat=n):
            w = "".join(sectors)
            ordinary = "5" in w and sum(1 if c == "3" else 2 for c in w) == 6
            if not (ordinary or w == "33333") or w[-1] == "5":
                continue
            if w[0] == "6":
                yield w
            if w[0] == "3" and w[1] != "5":
                other = w[0] + w[:0:-1]
                if (w[-1], w) <= (other[-1], other):
                    yield w


def check(exe, budget, inputs, side=False):
    cmd = [exe, str(budget)] + (["--side"] if side else [])
    data = "".join(" ".join(w) + "\n" for w in inputs)
    lines = subprocess.check_output(cmd, input=data, text=True).splitlines()
    rows = []
    for w, line in zip(inputs, lines, strict=True):
        values = line.split()
        name, info = values[:len(w)], values[len(w):]
        if tuple(name) != w or len(info) != (3 if side else 4):
            raise ValueError(line)
        result, n, level = info[:3]
        n = int(n)
        if result not in ("excluded", "open", "budget") or not 0 < n <= budget:
            raise ValueError(line)
        row = dict(result=result, nodes=n, max_bisections=int(level))
        if result == "excluded":
            if not n % 2:
                raise ValueError(line)
            row["terminal_boxes"] = (n+1)//2
        if side:
            row.update(star=w[0], face="T" if w[0][0] == "3" else "Z")
        else:
            row.update(fans=w, sign_splits=int(info[3]))
        rows.append(row)
    return rows


def replay(out, budget=400000):
    collars = sorted(census(), key=lambda r: (r[0].count("43333"), r[0]))
    last, marks = collars.pop()
    if last != ("43333",)*4 or marks:
        raise ValueError(last)
    sides = [(s,) for s in sorted(side_stars())]
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "collar"
        subprocess.run(["c++", "-O3", "-std=c++20", HERE/"collar.cpp", "-o", exe], check=True)
        rows = check(exe, budget, [w for w, _ in collars])
        for row, (w, marks) in zip(rows, collars, strict=True):
            row.update(marks=marks, five=w.count("43333"))
        parts = check(exe, budget, sides, side=True)
    outcomes = {row["result"] for row in parts}
    last_result = "budget" if "budget" in outcomes else "open" if "open" in outcomes else "excluded"
    final = dict(fans=last, marks=0, five=4, result=last_result, side_stars=parts,
                 nodes=sum(p["nodes"] for p in parts),
                 max_bisections=max(p["max_bisections"] for p in parts))
    if last_result == "excluded":
        final["terminal_boxes"] = sum(p["terminal_boxes"] for p in parts)
    rows.append(final)
    counts = Counter(row["result"] for row in rows)
    remaining = [row["fans"] for row in rows if row["result"] != "excluded"]
    report = dict(budget=budget, counts=counts, remaining=remaining,
                  terminal_boxes=sum(row.get("terminal_boxes", 0) for row in rows), rows=rows)
    out.mkdir(exist_ok=True, parents=True)
    (out/"collar.json").write_text(json.dumps(report, indent=2)+"\n")
    print("Isolated rectangle", dict(counts), "terminal boxes on exclusions",
          report["terminal_boxes"], "remaining", remaining, flush=True)
    if len(rows) != 204 or len(parts) != 6 or remaining:
        raise RuntimeError("The published reduction was not reproduced. Inspect collar.json.")



if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=HERE.parents[3]/"output/z-universal/strict/rectangles")
    args = cli.parse_args()
    replay(args.output)
