"""Generate the strict rectangle-free families. No catalogue input.

The three classes are covered by the pure census, the cap argument
and the thirteen-exception theorem in roofs/main.tex. The local
inequality checks precede construction. No previous maps are read.
"""

from collections import Counter, defaultdict
from pathlib import Path
from time import monotonic
import json, argparse, subprocess, sys
from construct import construct, key, signature


def branch(fs):
    p, u = signature(fs)
    degree = Counter(x for v, _ in fs for x in v)
    off = set(degree) - {x for v, _ in fs if len(v) == 5 for x in v}
    assert p + u < 12 and all(w[0] != 4 for v, w in fs)
    if p == 0:
        return "no pentagon"
    if all(degree[x] == 5 for x in off):
        return "only apices off pentagons"
    return "pentagons and a nonapex off them"


def local_checks(out):
    root = Path(__file__).resolve().parent
    checks = [root / "roofs" / (name + "_check.py")
              for name in ("local", "upper", "ue", "free6", "four")]
    checks.append(root / "check_high.py")
    with (out / "exception-checks.txt").open("w") as log:
        for path in checks:
            print(path.relative_to(root), file=log, flush=True)
            result = subprocess.run([sys.executable, path], check=True,
                                    stdout=subprocess.PIPE, text=True)
            print(result.stdout, end="", file=log)
            print(result.stdout, end="", flush=True)


def exceptions(rows):
    """Extract by sector multiset, independently of construction names."""
    for line, row in enumerate(rows, 1):
        if not row["p"]:
            continue
        sectors = defaultdict(list)
        for vertices, word in row["faces"]:
            for vertex, angle in zip(vertices, word):
                sectors[vertex].append(angle)
        stars = sorted("".join(map(str, sorted(a))) for a in sectors.values()
                       if 5 not in a and sorted(a) != [3] * 5)
        if stars:
            yield dict(line=line, free_nonapices=stars, **row)


def generate(out):
    start = monotonic()
    out.mkdir(parents=True, exist_ok=True)
    local_checks(out)
    rows, stats = construct()
    (out / "pentagons.jsonl").write_text(
        "".join(json.dumps(o, separators=(",", ":")) + "\n" for o in rows)
    )
    print("Pentagon constructions", len(rows), stats, flush=True)
    from pure.pure import run as no_pentagons

    answers, counts = no_pentagons(out / "pure")
    for entry in answers:
        p, u = signature(entry["faces"])
        rows.append(dict(family="pentagon-free", p=p, u=u, **entry))
    assert len(set(key(o["faces"]) for o in rows)) == len(rows)
    for o in rows:
        o["branch"] = branch(o["faces"])
    (out / "thirteen.jsonl").write_text(
        "".join(json.dumps(o, separators=(",", ":")) + "\n" for o in exceptions(rows))
    )
    summary = dict(
        types=len(rows),
        families=Counter(o["family"] for o in rows),
        branches=Counter(o["branch"] for o in rows),
        p=Counter(o["p"] for o in rows),
        cut_search=stats,
        pentagon_free=counts["decisions"],
        seconds=round(monotonic() - start, 3),
    )
    (out / "types.jsonl").write_text(
        "".join(json.dumps(o, separators=(",", ":")) + "\n" for o in rows)
    )
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parents[3] / "output/z-universal/strict",
    )
    generate(cli.parse_args().output)
