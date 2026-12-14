"""Compare rectangle-free searches. Only unsampled levels are exact."""

import argparse
import json
import subprocess
import sys
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "comparison"))
from collections import Counter
from itertools import product

import shared_growth as g
from global_collar_menu import prepared
from openings.canon import key

ROOTS = ["333", "366", "3333", "3336"]


def star_id(w):
    return min(v[i:] + v[:i] for v in (w, w[::-1]) for i in range(len(w)))


# If there is no free vertex, an obtuse corner of a Z lies on a pentagon.
OTHER = ["33333", "356", "566", "556", "3356", "3536"]


def menu(folder, earlier, lo, hi, local):
    # A strictly convex link has every side shorter than half its
    # perimeter, which itself is strictly less than 360 degrees.
    remove = set(earlier)
    if local:
        remove.update(["335", "356", "556"])
    degrees = {60: "3", 108: "5", 120: "6"}
    stars = tuple(
        w
        for d in (3, 4, 5)
        for w in product(degrees, repeat=d)
        if 2 * max(w) < sum(w) < 360
        and w.count(108) <= hi
        and star_id("".join(degrees[i] for i in w)) not in remove
    )
    kinds = tuple("APTZ" if hi else "ATZ")
    masks, _ = prepared(kinds, stars, 128, str(folder / "menu"))
    rows = g.pack(masks)
    # A bit tracks a possible final pentagon count. The probe replaces
    # the original cost table with the two exact totals 5p and 24-2p.
    jobs = [
        dict(inventory=dict(Z=2, P=p), histogram=(4, 0, 0), rows=rows, roots=0)
        for p in range(lo, hi + 1)
    ]
    return jobs, len(rows)


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--lo", type=int, default=1)
    ap.add_argument("--hi", type=int, default=7)
    ap.add_argument("--root", choices=ROOTS + OTHER, nargs="+")
    ap.add_argument(
        "--whole", action="store_true", help="include the cases without free nonapices"
    )
    ap.add_argument("--width", type=int, default=512)
    ap.add_argument("--repeat", type=int, default=6)
    ap.add_argument("--seed", type=int, default=273)
    ap.add_argument("--raw", action="store_true", help="retain 533, 536 and 556")
    ap.add_argument(
        "--exact", action="store_true", help="unlimited depth-first growth, no sampling"
    )
    ap.add_argument(
        "--out", type=Path, default=HERE.parents[2] / "tmp/z-universal/strict-trial"
    )
    a = ap.parse_args()
    if a.whole and a.root:
        ap.error("select either --root or --whole")
    if not a.root:
        a.root = ROOTS + OTHER if a.whole else ROOTS
    assert 0 <= a.lo <= a.hi <= 12 and min(a.repeat, a.width) > 0
    if a.exact:
        a.width, a.repeat = 0, 1
    folder = a.out.resolve()
    folder.mkdir(parents=True, exist_ok=True)
    worker = folder / "probe"
    subprocess.run(
        ["c++", "-std=c++17", "-O3", HERE / "probe.cpp", "-o", worker], check=True
    )
    results = []
    full = {}
    for w in a.root:
        jobs, n = menu(
            folder, (ROOTS + OTHER)[: (ROOTS + OTHER).index(w)], a.lo, a.hi, not a.raw
        )
        if not n:
            print(w, "empty menu")
            continue
        path = folder / f"{w}.input"
        words, _ = g.write_table(path, jobs, 128, 128)
        if w not in words:
            print(w, "empty root")
            continue
        dump = folder / f"{w}.maps"
        cmd = [
            worker,
            path,
            str(words.index(w)),
            str(a.lo),
            str(a.width),
            str(a.seed),
            str(a.repeat),
            dump,
        ]
        print(w, n, "collars", flush=True)
        trials = []
        for line in subprocess.check_output(cmd, text=True).splitlines():
            seed, nodes, size, depth, partial, hits, *initial = line.split()
            trials.append(
                dict(
                    seed=int(seed),
                    visited=int(nodes),
                    estimated=float(size),
                    depth=int(depth),
                    sampled_levels=int(partial),
                    closed_visits=int(hits),
                    full_level_sizes=list(map(int, initial)),
                )
            )
        assert len(trials) == a.repeat
        if not trials[0]["sampled_levels"]:
            rows = dump.read_text().splitlines()
            assert len(rows) == trials[0]["closed_visits"]
            for row in rows:
                bit, *faces = row.split()
                fs = []
                for f in faces:
                    verts, idx = zip(*(map(int, x.split("/")) for x in f.split(",")))
                    fs.append([list(verts), [int(words[i][0]) for i in idx]])
                assert sum(len(v) == 5 for v, t in fs) == a.lo + int(bit)
                full[key(fs)] = fs
        estimates = [x["estimated"] for x in trials]
        if not trials[0]["sampled_levels"]:
            print("  exhausted", trials[0]["visited"], "nodes", flush=True)
        else:
            print(
                "  estimated mean %.3g, median %.3g, range %.3g ... %.3g"
                % (mean(estimates), median(estimates), min(estimates), max(estimates)),
                flush=True,
            )
        results.append(
            dict(
                root=w,
                collars=n,
                mean=mean(estimates),
                median=median(estimates),
                trials=trials,
            )
        )
    name = f"probe-{a.lo}-{a.hi}-{'raw' if a.raw else 'local'}-{a.width}-{a.repeat}"
    if a.exact:
        name = f"probe-{a.lo}-{a.hi}-{'raw' if a.raw else 'local'}-exact"
    if a.whole:
        name += "-whole"
    elif a.root != ROOTS:
        name += "-" + "-".join(a.root)
    info = dict(
        lo=a.lo,
        hi=a.hi,
        width=a.width,
        requested_roots=a.root,
        trivalent_filter=not a.raw,
        results=results,
        distinct_from_unsampled_roots=len(full),
    )
    if full:
        sys.path.insert(0, str(HERE.parent / "openings"))
        from openings.direct import direct_length_test

        keep = [
            fs
            for fs in full.values()
            if direct_length_test(
                fs,
                {(i, v[j - 1]) for v, t in fs for j, i in enumerate(v) if i < v[j - 1]},
            )
        ]
        info["positive_length_maps"] = keep
        print(
            len(full),
            "distinct in exhausted roots,",
            len(keep),
            "positive lengths",
            flush=True,
        )
    if (
        a.hi == 0
        and a.root == ROOTS
        and all(not r["trials"][0]["sampled_levels"] for r in results)
    ):
        from pure.pure import classify

        verdicts = Counter()
        good = []
        for fs in full.values():
            stage, witness = classify(fs)
            verdicts[stage] += 1
            if witness:
                good.append(fs)
        info.update(decisions=verdicts, positive_maps=good)
        print("Pentagon-free control", len(full), verdicts, flush=True)
    (folder / (name + ".json")).write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    main()
