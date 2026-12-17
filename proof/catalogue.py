"""Algorithm 14.2. Compare pass counts with opening orbits on each ordinary core."""

import argparse
import csv
import gzip
import json
import sys
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from five import configure

configure()
import b_inverse
import decagon
import large
import maps
import phase
import reconcile
import reduction as r
from check import key, read, require, rows

RECORDS = HERE.parent / "results"


def later_maps(run):
    """Yield finite maps after B, from a combined census or the shorter deposit."""
    priority = reconcile.order()
    if run is not None:
        require(read(run / "receipt.json")["task"] == "all", "expected a combined run")
        for name in list(priority.values())[17:]:
            with gzip.open(run / "results" / name / "types.jsonl.gz") as src:
                for line in src:
                    row = json.loads(line)
                    require(key(row["darts"]) == row["id"], name)
                    yield name[3:], tuple(map(tuple, row["darts"]))
        return

    # No map streams were deposited for the three short parallel-section passes.
    for n in (20, 16, 12):
        for code in large.high(n)[0] - large.series(n):
            yield f"C{n}", code
    for name in ("21-C10", "22-C8", "23-C6"):
        skip = set() if name == "21-C10" else large.series(int(name[4:]))
        with gzip.open(RECORDS / name / "types.jsonl.gz") as src:
            if name == "21-C10":
                next(src)  # header
            for line in src:
                row = json.loads(line)
                code = (tuple(map(tuple, row["darts"])) if name == "21-C10"
                        else r.polygons_code(row["faces"]))
                if code in skip:
                    skip.remove(code)
                else:
                    yield name[3:], code
        require(not skip, (name, "missing series"))
    five = r.load_maps(RECORDS / "five/types.json.gz")
    skip = {maps.standard(kind, n) for kind in ("prism", "antiprism") for n in (3, 4, 5)}
    require(skip <= five, "missing small series")
    for code in five - skip:
        yield reconcile.owner(code, priority)[3:], code


def panels(code):
    """Necessary on a Family 1 core. Only constant words carry 4, 5 or 10 here."""
    labels = Counter(a for a, _, _ in code)
    p, d, rectangles = (labels[k] // k for k in (5, 10, 4))
    return p + d == 12 and (d > 0 or rectangles == 30 or len(code) == 12 * 5)


def tips_and_bevels(t):
    """Necessary for Families 2–5, evaluated on the ordinary core."""
    rectangles = [f for f in t.faces if t.label[f[0]] == 4]
    p = len(t.pentagons)
    other = len(t.faces) - p - len(rectangles)

    def bevel(f):
        opposite = [t.twin[i] for i in f]
        pairs = [(t.label[d], t.label[t.follow[d]]) for d in opposite]
        return pairs in ([(3, 3), (6, 6)] * 2, [(6, 6), (3, 3)] * 2)

    return 20 <= other <= 40 and p + len(r.tips(t)) + 2 * sum(map(bevel, rectangles)) >= 12


def contributions(run):
    """First count by complete canonical tuple. A digest only checks a file index."""
    folder = (run / "parts/B/results" if run is not None else RECORDS) / "17-B"
    ordinary = sorted(r.load_maps(folder / "cores.json.gz"))
    paired = sorted(r.load_maps(folder / "paired.json.gz"))
    require(all(map(b_inverse.paired, paired)), "paired branch")
    require(not any(map(panels, ordinary)), "ordinary B core passes the panel test")
    counts = defaultdict(Counter)
    decorated = []
    for row in rows(folder / "counts.tsv"):
        kind, i, n = row["kind"], int(row["index"]), int(row["types"])
        if kind == "ordinary":
            core = ordinary[i]
            require(i == len(counts), "ordinary index")
            counts[core]["B"] = n
        else:
            require(kind == "paired" and i == len(decorated), "paired index")
            core = paired[i]
            decorated.append(n)
        require(key(core) == row["sha256"] and n > 0, ("B contribution", kind, i))
    require(len(counts) == len(ordinary) and len(decorated) == len(paired), "missing B row")

    seen, dodecahedra = set(), set()
    for name, code in later_maps(run):
        require(code not in seen, ("repeated later array", name))
        seen.add(code)
        # Without four incident 6s there is no edge to contract (Definition 6.1).
        cut = any(a == 6 == code[s][0] == code[t][0] == code[code[t][1]][0] for a, s, t in code)
        core = r.contract(code)[0] if cut else code
        if panels(core):
            require(core == code, "Family 1 must be its own ordinary core")
            dodecahedra.add(code)
        else:
            counts[core][name] += 1
    require(dodecahedra.isdisjoint(counts), "Family 1 overlap")
    print(f"Family 1: {sum(decorated):,} paired and {len(dodecahedra):,} later types.")
    # Chapter 5 supplies the lower bounds. Equality proves the necessary tests sufficient.
    require(sum(decorated) == 22_916_715 and len(dodecahedra) == 48_590, "Family 1")
    return counts, set(paired)


# The seven rows of the completed-graph table. Each digit denotes a vertex.
GRAPHS = {
    6: ("01 12 23 34 40 05 15 25 35 45", "01 12 23 34 40 05 15 25 35 45 06 16"),
    7: ("02 03 12 13 23 46 47 56 57 67",),
    8: ("02 03 12 13 23", "02 03 12 13 23 45", "02 03 12 13 23 04 15", "02 03 12 13 23 04"),
    9: ("",),
    10: ("01", "01 23", "01 12", "01 12 23", "01 12 23 34", "01 23 34"),
    11: ("01 12 20", "01 12 20 03", "01 12 20 03 14", "01 12 20 03 34"),
    13: ("01 12 23 30", "01 12 23 34 45 56 67 70", "01 12 20 34 45 53 03 14 25",
         "01 12 20 34 45 53 03 14", "01 12 23 30 45 56 67 74 04 15 26 37 05 16 27 34"),
}


def graph_key(edges):
    """Omit isolated vertices and minimize the edge list within degree classes."""
    degree = Counter(v for e in edges for v in e)
    require(len(degree) <= 8, "unexpected completed graph")
    blocks = [permutations(v for v in degree if degree[v] == d) for d in sorted(set(degree.values()))]
    best = None
    for parts in product(*blocks):
        ix = {v: j for j, v in enumerate(sum(parts, ()))}
        value = tuple(sorted(tuple(sorted((ix[u], ix[v]))) for u, v in edges))
        if best is None or value < best:
            best = value
    return best


def openings(core):
    """Count all contact subsets, their orbits, and the feasible orbits, in that order."""
    t = r.CoreTopology(core)
    form = r.insert_wheels(core, r.tips(t))
    pairs = r.CoreTopology(form).optional.values()
    graph = graph_key([(i, j) for ((_, i), (_, j)) in pairs])
    if not t.optional:
        return form, graph, 1, 1, 1  # The occurring core witnesses the empty opening.
    large_faces = [len(f) for f in t.faces if len(f) > 6]
    if 10 in large_faces:
        system = decagon.full(t)
    else:
        # With a single 20-gon its equation follows by edge cancellation.
        require(large_faces in ([], [20]), "unhandled large face")
        system = r.matrix(t, omit_large=bool(large_faces))
    feasible = phase.balance(*system)
    group = list(r.vertex_actions(t))
    orbits = accepted = 0
    for subset in b_inverse._choices(t.optional, group):
        orbits += 1
        accepted += feasible(subset)
    return form, graph, 2 ** len(t.optional), orbits, accepted


def compare(run, workers):
    counts, paired = contributions(run)
    print(f"Counted pass contributions on {len(counts):,} ordinary cores.", flush=True)
    print("Cores shared by B and later passes:", sum("B" in c and len(c) > 1 for c in counts.values()))
    classes = {}
    for family, words in GRAPHS.items():
        for word in words:
            graph = graph_key([tuple(map(int, e)) for e in word.split()])
            require(graph not in classes, "ambiguous completed graph")
            classes[graph] = family

    selected = []
    earlier = 0
    for core, c in counts.items():
        if tips_and_bevels(r.CoreTopology(core)):
            earlier += sum(c.values())
            continue
        base = r.base(core)
        require(base not in paired and not b_inverse.paired(base), ("paired base", key(core)))
        selected.append(core)
    print(f"Families 2–5: {len(counts) - len(selected):,} cores, {earlier:,} types.")
    require(earlier == 17_463_561 + 10_378_824 + 1_361_433 + 1_094_453, "Families 2–5")

    detail, forms, graphs = [], set(), set()
    with phase.pool(workers) as pool:
        results = pool.imap(openings, selected, chunksize=8)
        for core, (form, graph, subsets, orbits, accepted) in zip(selected, results, strict=True):
            require(graph in classes, ("unknown completed graph", key(core)))
            b, total = counts[core]["B"], sum(counts[core].values())
            require(total == accepted, (key(core), "pass and opening counts", total, accepted))
            detail.append((classes[graph], key(core), b, total - b, total, subsets, orbits,
                           orbits - accepted, accepted))
            forms.add(form)
            graphs.add(graph)
    require(graphs == classes.keys(), "missing completed graph")
    print(f"{len(graphs)} completed graphs, {len(forms):,} forms, {len(detail):,} cores.")
    return sorted(detail)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", nargs="?", type=Path, help="combined census (default: deposited records)")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--by-core", type=Path, help="write a new tab-separated comparison table")
    args = parser.parse_args()
    detail = compare(args.run, args.workers)
    fields = "family core_id B later D subsets orbits excluded O".split()
    if args.by_core:
        with args.by_core.open("x", encoding="ascii", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            writer.writerows(detail)
    print("family", "cores", *fields[2:], sep="\t")
    for family in [*GRAPHS, "all"]:
        subset = detail if family == "all" else [row for row in detail if family == row[0]]
        print(family, len(subset), *map(sum, zip(*(row[2:] for row in subset))), sep="\t")
    print("Shared cores in the seven families:", sum(b > 0 and late > 0 for _, _, b, late, *_ in detail))
    contacts = Counter(row[5].bit_length() - 1 for row in detail)
    print(f"{contacts[0]:,} cores without contacts and {len(detail) - contacts[0]:,} with 1 to {max(contacts)}.")


if __name__ == "__main__":
    main()
