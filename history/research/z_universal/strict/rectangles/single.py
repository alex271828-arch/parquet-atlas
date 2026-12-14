"""Upper bound for isolated R collars with fewer than two marked edges.

The rings include whole vertex stars, but do not choose the other faces.
No known maps, no closed-body search, and no opening conjecture as input.
"""
import argparse
from collections import Counter
import json
from pathlib import Path

from screen import allowed, angular_rings, diagram, g


def marks(r):
    return sum(w[1] == r[(i+1) % 4][-1] == 120 for i,w in enumerate(r))


def screen(bins):
    stars = [w for w in allowed() if 90 not in w or
             (w.count(90) == 1 and 360-sum(w)-12*w.count(108) == 30 and
              not (len(w) == 3 and 108 in w))]
    rows = []
    for kind,r in angular_rings("PRTAZ", stars):
        if kind == "R":
            if marks(r) >= 2:
                continue
        elif sum(w.count(90)-int(w[1] == 90) for w in r) > 1:
            # Two facets meet in a single vertex or side at most.
            continue
        rows.append(r)
    rows.sort(key=lambda r: -len(r))
    domains, _ = diagram(rows, bins, sum(len(r)==5 for r in rows))
    survivors = []
    for r in domains:
        if r[0][0] == 90:
            [row] = g.pack({r: domains[r]})
            survivors.append(dict(short=marks(r), five=sum(len(w)==5 for w in r), **row))
    return dict(bins=bins, before=sum(r[0][0]==90 for r in rows),
                after=len(survivors),
                by_marks=Counter(o["short"] for o in survivors),
                with_five=Counter(o["short"] for o in survivors if o["five"])), survivors


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--bins", type=int, default=256)
    args = parser.parse_args()
    stats, rows = screen(args.bins)
    print(stats)
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        data = dict(summary=stats, collars=rows)
        (args.output / "single.json").write_text(json.dumps(data, indent=2)+"\n")
