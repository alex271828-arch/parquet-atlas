"""Generate all elementary one-step children of given realizable parents.

Use --input PATH for JSON Lines records with a faces field. Source labels
default to the one-based line number. The built-in controls are the six
terminals at d=11 and d=10 from the independent terminal sweep. A size
limit below the proved bound is a restricted experiment.
"""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

from open_vertices import (
    allowed_fans,
    as_jsonl,
    BASE,
    boxes,
    check,
    controls,
    decide,
    direct_length_test,
    edges,
    key,
    links,
    minimal,
    passes,
    quotient,
)
from general_disks import expand
from general_join import face_tables, joins


def proper(f):
    """The template gluing builds rotations. Check polyhedral intersections."""
    at = defaultdict(list)
    darts = {}
    for j, (vs, w) in enumerate(f):
        if len(set(vs)) != len(vs):
            return False
        for i, x in enumerate(vs):
            if (vs[i - 1], x) in darts:
                return False
            darts[vs[i - 1], x] = j
            at[x].append(j)
    if len(at) - len(darts) // 2 + len(f) != 2 or any(
        (b, a) not in darts for a, b in darts
    ):
        return False
    met = {}
    for x, adj in at.items():
        for pair in combinations(adj, 2):
            if pair in met:
                y = met[pair]
                if y is None or {darts.get((x, y)), darts.get((y, x))} != set(pair):
                    return False
                met[pair] = None
            else:
                met[pair] = x
    return True


def candidates(faces, counts, allowed, table, limit=15):
    code = key(faces)
    seen = set()
    for row in joins(faces, allowed, table, limit):
        if all(r.size == 1 for r in row.values()):
            continue
        counts["joins"] += 1
        f, z = expand(faces, row)
        if not proper(f):
            continue
        check(passes(f, allowed))
        check(key(quotient(f, z)) == code)
        counts["polyhedral"] += 1
        if not direct_length_test(f, {e for vs, _ in f for e in edges(vs)}):
            continue
        counts["positive"] += 1
        if not minimal(f, z):
            continue
        counts["elementary"] += 1
        k = key(f)
        if k in seen:
            continue
        seen.add(k)
        counts["distinct"] += 1
        yield dict(faces=f, zero=sorted(z))


def run(inputs, out, workers=1, replay=False, limit=15):
    if not 1 <= limit <= 15:
        raise ValueError("vertex limit outside 1 to 15")
    allowed = allowed_fans()
    table = face_tables(allowed)
    counters = {}
    children = []
    for name, f in inputs:
        check(name not in counters)
        start = monotonic()
        counter = counters[name] = Counter()
        for child in candidates(f, counter, allowed, table, limit):
            children.append(dict(source=name, **child))
        print(name, counter, f"{monotonic() - start:.3f}s", flush=True)
    path = out / "verdicts.jsonl"
    old = (
        [json.loads(l) for l in path.read_text().splitlines()]
        if replay
        else [None] * len(children)
    )
    lines = boxes([links(c["faces"]) for c in children]) if children else []
    check(len(children) == len(old) == len(lines))
    jobs = [
        (i, c["faces"], line, r)
        for i, (c, line, r) in enumerate(zip(children, lines, old), 1)
    ]
    if workers == 1:
        results = list(map(decide, jobs))
    else:
        with ProcessPoolExecutor(workers) as pool:
            results = list(pool.map(decide, jobs))
    types = []
    for i, (c, r) in enumerate(zip(children, results), 1):
        counters[c["source"]][r["status"]] += 1
        if r["status"] == "realized":
            types.append(dict(line=i, **c))
    total = sum(counters.values(), Counter())
    report = dict(
        scope="Elementary openings of each input parent, one step up to reflection",
        maximum_vertex_copies=limit,
        unrestricted=limit == 15,
        by_source=counters,
        total=total,
        distinct_types=len({key(c["faces"]) for c in types}),
    )
    if not replay:
        out.mkdir(parents=True, exist_ok=True)
    for dest, txt in [
        (path, as_jsonl(results)),
        (out / "types.jsonl", as_jsonl(types)),
        (out / "summary.json", json.dumps(report, indent=2) + "\n"),
    ]:
        if replay:
            check(dest.read_text() == txt)
        else:
            dest.write_text(txt)
    print(total, "distinct children", report["distinct_types"])
    return report


def read(args):
    if not args.input:
        for name, faces in controls():
            if args.include_12 or not name.startswith("d12."):
                yield name, faces
    else:
        for i, line in enumerate(args.input.read_text().splitlines(), 1):
            record = json.loads(line)
            yield str(record.get("name", i)), record["faces"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--input", type=Path)
    group.add_argument("--include-12", action="store_true")
    parser.add_argument("--limit", type=int, default=15)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if (args.input or args.limit != 15 or args.include_12) and not args.folder:
        parser.error("use --folder for nondefault experiments")
    run(
        read(args),
        args.folder or BASE / "terminal-growth/general/controls",
        args.workers,
        args.verify,
        args.limit,
    )
