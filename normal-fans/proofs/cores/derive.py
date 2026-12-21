"""Derive the PFan Atlas cores, generators and fan incidences from maximal fans."""

import argparse
import gzip
import json
import os
import shlex
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import exceptional
from algebra import Host, accepts, act, orbit
from cover import Cover
from emit import prep
from erasures import draw, erasures
from fixed import bevel
from generate import equations, generators
from series import standard
from tiles import rings

HOME = Path(__file__).resolve().parent
MODES = ("fixed", "open", "bevel", "truncation", "mixed", "exceptional")


def covers(folder, sources):
    """Enumerate reduced spherical tilings and identify the first-stage maps."""

    def run(*args, **kw):
        subprocess.run(args, cwd=folder, check=True, **kw)

    with (folder / "data.in").open("w") as stream:
        for i, rows in enumerate(sources.values(), 1):
            prep(i, Cover(rows), stream)
    run(
        *shlex.split(os.environ.get("CXX", "c++")),
        "-O3",
        "-std=c++20",
        HOME / "weave.cpp",
        "-o",
        folder / "weave",
    )
    with (
        open(folder / "data.in") as data,
        open(folder / "records.jsonl", "w") as results,
        open(folder / "search.log", "w") as log,
    ):
        run(folder / "weave", stdin=data, stdout=results, stderr=log)
    stats = [list(map(int, s.split())) for s in (folder / "search.log").read_text().splitlines()]
    assert [row[0] for row in stats] == list(range(1, len(sources) + 1))
    print(
        "Chamber placements",
        sum(s[1] for s in stats),
        "embedded covers",
        sum(s[3] for s in stats),
        "first-stage maps",
        stats[-1][4],
        flush=True,
    )


def kind(tags):
    kinds = {
        "axis": "open", "open4": "open", "open": "open",
        "pair": "bevel", "bevel8": "bevel", "bevel": "bevel",
        "cap3": "truncation", "cap5": "truncation",
    }
    classes = {kinds[tag] for tag in tags}
    return "mixed" if len(classes) > 1 else next(iter(classes), "fixed")


def possible(gen, required, optional):
    """Some nonempty union must include required and may also use optional."""
    available = required | optional
    usable = [g & required for g in gen if g & available == g]
    return accepts(usable, required)


def carrying_hosts(item, positions, gen, routes, hosts):
    """Fix the added sites, then test each placement of the tiling separately."""
    index, code, openings, banks, _, _ = item
    required, old = positions[index]
    chambers = list(rings([code[d][1] for _, _, d in code]))
    result = set()
    for (h, *darts), where in routes:
        # A reflected rooting reverses chamber order but keeps the same
        # chamber darts. A bevel needs a marked triangle on each side.
        marked = set(darts)
        cuts = [a for a in openings if chambers[a][0] in marked]
        edges = [a for a in banks if a in marked and code[a][2] in marked]
        assert len(marked) == 4 * len(cuts) + 6 * len(edges)
        optional = sum(1 << old[j] for j, a in enumerate(openings or banks) if a in (cuts or edges))
        name = f"G{h:03}"
        if name not in result and possible(gen, required, optional):
            hosts[name].lift(code, [h, *where], cuts, edges)
            result.add(name)
    return result


def ordinary(folder, hosts):
    bound = max(len(s) for h in hosts.values() for s in h.stars)
    excluded = {c for j in range(3, bound + 1) for _, c in standard(j, True)}
    by_map, routes = defaultdict(list), {}
    stats = Counter()
    with (folder / "records.jsonl").open() as stream, (folder / "routes.jsonl").open() as paths:
        for i, (line, route) in enumerate(zip(stream, paths, strict=True), 1):
            c, op, occurrences, place = json.loads(line)
            routes[i] = json.loads(route)
            assert {key[0] for key, _ in routes[i]} == set(dict(occurrences))
            banks = bevel(c)
            assert not (op and banks)
            h = Host(c)
            cuts = list(erasures(h))
            removed = 0
            for _, walls in cuts:
                assert walls and not removed & walls
                removed |= walls
            code = tuple(map(tuple, c))
            if code in excluded:
                assert not cuts and not op and not banks
            top = (1 << (len(c) // 2)) - 1
            key = h.contract(top ^ removed) if cuts else code
            by_map[key].append((i, c, op, banks, place, cuts))
    print("After second erasures", len(by_map), flush=True)
    for key, items in by_map.items():
        name, base, bits, tags, group, n, positions = draw(key, items, hosts, stats)
        gen = generators(*equations(hosts[name], base, bits))
        if not gen:
            stats["infeasible"] += 1
            continue
        if key in excluded:
            assert not bits and gen == [0]
            stats["in the four infinite series"] += 1
            continue
        full = (1 << len(bits)) - 1
        assert accepts(gen, full)
        assert all(act(x, g) in gen for x in gen for g in group)
        assert all(not accepts(set(gen) - {x}, x) for x in gen)
        if n:
            stats["feasible with added sites"] += 1
        if any(t.startswith("cap") for t in tags):
            assert all(t.startswith("cap") for t in tags)
            assert set(gen) == {0, *(1 << j for j in range(n))}
        # The first attainable tiling determines the order of the output.
        original, carrying = [], set()
        first_stage = full ^ ((1 << n) - 1)
        for item in items:
            i = item[0]
            required, _ = positions[i]
            if possible(gen, required, first_stage):
                original.append(i)
                local = carrying_hosts(item, positions, gen, routes[i], hosts)
                assert f"G{item[4][0]:03}" in local
                carrying.update(local)
        assert original and name in carrying
        yield (
            {
                "host": name,
                "constant": base,
                "bits": bits,
                "gen": gen,
                "kinds": tags,
                "mode": kind(tags),
                "group": group,
                "new": n,
                "original": original,
            },
            carrying,
        )
    print("Ordinary diagnostics", dict(stats), flush=True)


def derive(folder, sources, book):
    hosts = {h: Host(c) for h, c in sources.items()}
    modes, placements, orbits = Counter(), Counter(), Counter()
    incidences = {h: {m: [] for m in MODES} for h in hosts}

    def record(row, carrying):
        number = len(book) + 1
        row["core"] = number
        book.append(row)
        mode = row["mode"]
        for h in carrying:
            incidences[h][mode].append(number)
        modes[mode] += 1
        placements[mode] += len(row["gen"])
        orbits[mode] += len({min(orbit(s, row["group"])) for s in row["gen"]})

    for row, carrying in sorted(ordinary(folder, hosts), key=lambda t: t[0]["original"][0]):
        record(row, carrying)
    witness = {}
    for c in exceptional.enumerate_types(sources, source=witness):
        lengths = exceptional.solve(c)
        assert exceptional.verify(c, lengths)
        for h, walls in witness[c].items():
            assert hosts[h].contract(walls) == c
        name, base = next(iter(witness[c].items()))
        record(
            {
                "mode": "exceptional",
                "host": name,
                "constant": base,
                "bits": [],
                "kinds": [],
                "group": [[]],
                "gen": [0],
                "lengths": lengths,
            },
            witness[c],
        )
    (folder / "host-cores.json").write_text(json.dumps(incidences) + "\n")
    print(
        "Fan-core incidences", sum(len(ids) for row in incidences.values() for ids in row.values())
    )
    print("Kind, blocks, placed generators, generator orbits")
    for k in sorted(modes):
        print(k, modes[k], placements[k], orbits[k])
    print("Total", len(book), sum(placements.values()), sum(orbits.values()))
    print("Nonempty generators", sum(m != 0 for b in book for m in b["gen"]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fans", type=Path, help="fans.json produced by maximal.py")
    p.add_argument("directory", type=Path, help="new folder for the output and intermediates")
    args = p.parse_args()
    directory = args.directory.resolve()
    directory.mkdir(parents=True, exist_ok=False)
    raw = json.loads(args.fans.read_text())
    # Keep the eleven-sided prism and the strip of order six last for stable indices.
    extra = {"prism-11", "strip-6"}
    ordered = sorted(raw.keys() - extra, key=raw.get) + sorted(extra)
    assert len(ordered) == 141 and extra <= raw.keys()
    assert len({tuple(map(tuple, rows)) for rows in raw.values()}) == len(raw)
    names = {f"G{i:03}": name for i, name in enumerate(ordered, 1)}
    sources = {g: raw[name] for g, name in names.items()}
    (directory / "names.json").write_text(json.dumps(names, indent=2) + "\n")
    covers(directory, sources)
    blocks = []
    derive(directory, sources, blocks)
    data = json.dumps(blocks, separators=(",", ":")).encode("ascii")
    (directory / "basis.json.gz").write_bytes(gzip.compress(data, mtime=0))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    main()
