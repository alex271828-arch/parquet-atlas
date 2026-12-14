"""Independent equality branch enumeration for pass Z. No PP records enter."""

import argparse
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import monotonic

from canon import key
from direct import direct_length_test
from grow import compatible_maps, describe, expand
from lengths import OpeningLengths
from links import domains
from orbits import Orbits
from sources import MODELS, checked, choices


def solve(job):
    name, sites, cross_check = job
    p = 12 - len(sites)
    t = monotonic()
    result, error = checked(name, sites)
    info = dict(source=name, sites=sites, p=p)
    if not result:
        return dict(**info, rejected=error), []
    faces, coords = result
    options = domains(faces, coords)
    metric = OpeningLengths(faces)
    sym = Orbits(faces)
    stats = Counter()
    found = {}
    existing = any(len(w) == 4 and w[0] != w[2] for v, w in faces)
    for assignment in compatible_maps(faces, options):
        stats["compatible"] += 1
        tips, strips = describe(assignment)
        if not existing and not tips and not any(k == "Z" for _, _, k in strips):
            continue
        stats["with_z"] += 1
        if not sym.first(tips, strips):
            continue
        stats["orbits"] += 1
        yes = metric.test(tips, strips)
        if cross_check:
            opened = expand(faces, assignment, strips)
            offset = max(assignment) + 1
            zeros = {
                (v, v + offset) for v, state in assignment.items() if state.marks or state.tips
            }
            if direct_length_test(opened, zeros) != yes:
                raise ArithmeticError((name, sites, tips, strips))
            stats["direct_checks"] += 1
        if not yes:
            continue
        stats["positive"] += 1
        if not cross_check:
            opened = expand(faces, assignment, strips)
        code = key(opened)
        if code not in found:
            cert = metric.certificate(tips, strips)
            assert cert["feasible"]
            found[code] = dict(
                **info,
                faces=opened,
                cuts=tips,
                strips=strips,
                components=cert["components"],
                positive_pairs=cert["positive_pairs"],
            )
    # Every automorphic image must also have occurred in the labelled tree.
    if len(sym.seen) != stats["with_z"]:
        raise AssertionError((name, sites, "orbit coverage", len(sym.seen), stats))
    stats["types"] = len(found)
    stats["with_R"] = sum(any(z[2] == "R" for z in obj["strips"]) for obj in found.values())
    return dict(
        **info,
        vertices=len(coords),
        symmetries=len(sym.perms),
        counts=stats,
        seconds=round(monotonic() - t, 3),
    ), list(found.items())


def run(p, workers, out, cross_check=False):
    start = monotonic()
    jobs = [
        (n, L, cross_check)
        for k in range(12)
        if p is None or k == 12 - p
        for n in MODELS
        for L in choices(n)
        if len(L) == k
    ]
    out.mkdir(parents=True, exist_ok=True)
    totals = Counter()
    by_source = {n: Counter() for n in MODELS}
    rows = []
    seen = set()
    by_p = {}
    operations = Counter()
    # A failed run must never present a partial file as a finished census.
    partial = out / "types.partial.jsonl"
    with partial.open("w") as dst, ProcessPoolExecutor(workers) as pool:
        for row, types in pool.map(solve, jobs):
            rows.append(row)
            entry = by_p.setdefault(row["p"], Counter())
            c = Counter(row.get("counts", {}))
            totals.update(c)
            by_source[row["source"]].update(c)
            for code, obj in types:
                if code not in seen:
                    seen.add(code)
                    entry["types"] += 1
                    entry["rectangular"] += int(any(s[2] == "R" for s in obj["strips"]))
                    z = any(s[2] == "Z" for s in obj["strips"])
                    r = any(s[2] == "R" for s in obj["strips"])
                    kinds = (
                        (["corner"] if obj["cuts"] else [])
                        + (["Z"] if z else [])
                        + (["R"] if r else [])
                    )
                    operations["+".join(kinds) or "unchanged"] += 1
                    dst.write(json.dumps(obj, separators=(",", ":")) + "\n")
            print(
                f"{len(rows):3}/{len(jobs)}  p={row['p']:2}  {row['source']} {row['sites']}  "
                f"{c['compatible']} compatible  {c['orbits']} orbits with Z  "
                f"{c['types']} types  total {len(seen)}  {monotonic() - start:.1f}s",
                flush=True,
            )
    partial.replace(out / "types.jsonl")
    summary = dict(
        operations=operations,
        workers=workers,
        cross_check=cross_check,
        by_source=by_source,
        scope=p if p is not None else "all",
        parents=len(rows),
        productive=sum(bool(r.get("counts", {}).get("types")) for r in rows),
        totals=totals,
        distinct=len(seen),
        by_p=by_p,
        details=rows,
        seconds=round(monotonic() - start, 3),
    )
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    for name, data in by_source.items():
        print(
            name,
            "length tests",
            data["orbits"],
            "types",
            data["types"],
            "with R",
            data["with_R"],
        )
    print("Distinct types", len(seen), "from", summary["productive"], "productive parents")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--p", type=int, choices=range(1, 13), default=None)
    cli.add_argument("--workers", type=int, default=4)
    cli.add_argument(
        "--cross-check",
        action="store_true",
        help="repeat the length test on all expanded face equations",
    )
    cli.add_argument("--output", type=Path, default=Path("pass-z-equality"))
    args = cli.parse_args()
    run(args.p, args.workers, args.output, args.cross_check)
