"""Compose a finite census. Never read deposited results or target counts."""

import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from pathlib import Path
import shutil
import subprocess
import sys

from bounds import residual_signs
from check import key, read, require, rows
from maps import standard
from run import compressed, encoded

HERE = Path(__file__).resolve().parent
INPUT = HERE / "input"


@cache
def bracelet(word):
    return min(w[i:] + w[:i] for w in (word, word[::-1]) for i in range(len(w)))


def order():
    table = rows(INPUT / "order.tsv")
    mixed = {
        bracelet(tuple(map(int, row["word"].split())))
        for row in rows(INPUT / "words.tsv")
        if row["kind"] == "mixed"
    }
    result = {}
    for i, row in enumerate(table, 1):
        word = bracelet(tuple(map(int, row["word"].split())))
        require(word not in result and sum(Fraction(1, x) for x in word) == 1, "unique face words")
        require(row["pass_id"].startswith(f"{i:02}-"), "pass order")
        result[word] = row["pass_id"]
    require({w for w in result if len(set(w)) > 1} == mixed, "Pryakhin words")
    require(
        [w[0] for w in result if len(set(w)) == 1] == [20, 16, 12, 10, 8, 6, 5, 4, 3],
        "residual constant words",
    )
    return result


def owner(code, priority):
    """Use whole face words. A 6 at one corner need not indicate a hexagon."""
    from reduction import _cycles

    faces = _cycles([row[1] for row in code])
    words = (bracelet(tuple(code[i][0] for i in face)) for face in faces)
    return min(priority[w] for w in words)


def emit(folder, name, codes, verify):
    """A sorted stream of complete maps. IDs only index the entries."""
    path = folder / "results" / name / "types.jsonl.gz"

    def entries():
        for code in sorted(codes):
            yield {"id": key(code), "darts": code}

    if verify:
        with gzip.open(path, "rb") as source:
            for actual, expected in zip(source, entries(), strict=True):
                require(actual == encoded(expected), name + " map stream")
    else:
        path.parent.mkdir(parents=True)
        compressed(path, entries())


def b_total(part, receipt):
    totals = Counter()
    sizes = Counter()
    for row in rows(part / "results/17-B/counts.tsv"):
        family = row["kind"]
        require(family in ("ordinary", "paired") and int(row["index"]) == sizes[family], "B row order")
        count = int(row["types"])
        require(count > 0, "B family contributes")
        sizes[family] += 1
        totals[family] += count
    require(
        sizes
        == {"ordinary": receipt["cores"]["ordinary"], "paired": receipt["cores"]["paired_families"]},
        "B core coverage",
    )
    require(
        totals == {"ordinary": receipt["total"]["ordinary"], "paired": receipt["total"]["decorated"]},
        "B orbit sums",
    )
    require(sum(totals.values()) == receipt["total"]["types"], "B total")
    return dict(totals)


def components(folder, workers, *, sources=None, verify=False, replay=False):
    """Fresh traversal, or verify completed modules copied into the package."""
    parts = folder / "parts"
    for i, task in enumerate(("B", "five-bases")):
        target = parts / task
        if sources is not None:
            source = sources[i].resolve()
            if source in target.resolve().parents or any(p.is_symlink() for p in source.rglob("*")):
                raise ValueError("Choose independent, self-contained component directories")
            require(read(source / "receipt.json")["task"] == task, task + " component")
            shutil.copytree(source, target)
        command = [sys.executable, "-IBu"]
        if sources is not None or verify:
            require(read(target / "receipt.json")["task"] == task, task + " component")
            command += [str(HERE / "check.py"), str(target)]
            if replay:
                command.append("--replay")
        else:
            command += [str(HERE / "run.py"), "fresh", "--task", task, "--out", str(target)]
        subprocess.run([*command, "--workers", str(workers)], check=True)


def census(folder, workers, *, collect=None, verify=False, replay=False):
    from five import configure

    configure()
    import early, large, ten, hexagons, odd
    from reduction import load_maps

    priority = order()
    names = list(priority.values())
    B = folder / "parts/B"
    five = folder / "parts/five-bases"
    br = read(B / "receipt.json")
    fr = read(five / "receipt.json")
    require(br["task"] == "B" and fr["task"] == "five-bases", "component receipts")
    require(br["coverage"]["open_jobs"] == fr["coverage"]["open_jobs"] == 0, "all roots finished")
    require(br["stars"] == fr["stars"] == len(read(folder / "evidence/stars.json")), "star totals")
    b = priority[(3, 6, 6, 6, 6)]
    require(b == "17-B", "B order")
    totals = b_total(B, br)
    counts = Counter({b: sum(totals.values())})
    checks = {"B": totals, "large_angle_tests": residual_signs(), "odd": odd.verify()}
    standards = {standard(f, n): (f, n) for f in ("prism", "antiprism") for n in (3, 4, 5)}
    for n in (20, 16, 12, 10, 8, 6):
        for kind in ("prism", "antiprism", "end", "middle"):
            m = n if kind in ("prism", "antiprism") else n // 2
            code = standard(kind, m)
            require(code not in standards, "distinct standards")
            standards[code] = kind, m
    removed = defaultdict(list)

    def register(values, passes):
        by_pass = {name: [] for name in passes}
        for code in values:
            name = owner(code, priority)
            require(name in by_pass, "owner " + name + " outside generating branch")
            if code in standards:
                removed[name].append(standards.pop(code))
            else:
                by_pass[name].append(code)
        for name, items in by_pass.items():
            require(name not in counts, name + " accounted for twice")
            counts[name] = len(items)
            emit(folder, name, items, verify)
            print(f"{name}   {len(items):,} finite", flush=True)

    register(early.enumerate_maps(workers), names[:16])
    shared = B / "evidence" / b
    for n in (20, 16, 12, 10, 8, 6):
        name = priority[(n,) * n]
        if n == 10:
            checks[name] = ten.continuous_check()
            values = ten.enumerate_maps(workers, ten_dir=shared / "large/ten")
        elif n == 8:
            values, checks[name] = large.eight()
        elif n == 6:
            dest = folder / "evidence" / name
            values = hexagons.enumerate_maps(
                workers,
                shared / "search/raw.json.gz",
                folder=dest,
                collect=collect,
                verify=verify,
                replay=replay,
            )
            checks[name] = read(dest / "coverage.json")
        else:
            values, checks[name] = large.high(n)
        register(values, [name])
        del values
    register(load_maps(five / "results/five/types.json.gz"), names[23:])
    require(not standards and set(counts) == set(names), "standard families and pass coverage")
    require(sum(counts[name] for name in names[23:]) == fr["finite"]["types"], "five-word balance")

    table = ["pass_id\tfinite_types\tstandards_removed"]
    for name in names:
        labels = " ".join(f"{kind}({n})" for kind, n in sorted(removed[name]))
        table.append(f"{name}\t{counts[name]}\t{labels}")
    data = ("\n".join(table) + "\n").encode("ascii")
    path = folder / "results/passes.tsv"
    if verify:
        require(path.read_bytes() == data, "individual pass totals")
    else:
        path.write_bytes(data)
    total = sum(counts.values())
    print(f"{total:,} finite types across {len(counts)} passes", flush=True)
    return dict(
        passes=counts,
        finite_types=total,
        standards_removed=sum(map(len, removed.values())),
        checks=checks,
    )
