"""Check the deposited snapshot. This does not rerun the geometric enumeration."""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "proof" / "input"
R = ROOT / "results"
E = ROOT / "evidence"


def require(ok, context):
    if not ok:
        raise ValueError(f"Snapshot check failed at {context}")


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if path.suffix == ".tsv" else ","))


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def inventory(folder, size):
    entries = rows(folder / "inventory.tsv")
    require(len(entries) == len({e["path"] for e in entries}) == size, folder)
    for e in entries:
        path = (folder / e["path"]).resolve()
        require(path.is_relative_to(folder.resolve()), path)
        data = path.read_bytes()
        require(len(data) == int(e["bytes"]) and sha256(data).hexdigest() == e["sha256"], path)


def key(darts):
    # The original registers hash a tuple of integer triples in the stored order.
    return sha256(repr(tuple(map(tuple, darts))).encode("ascii")).hexdigest()


def codes(path):
    ids = [key(m) for m in read(path)]
    require(len(ids) == len(set(ids)), path)
    return ids


def total(table, field="types"):
    return sum(int(r[field]) for r in table)


def word_dictionary(words, evidence):
    def canonical(record):
        w = tuple(map(int, record["word"].split()))
        require(len(w) >= 3 and min(w) >= 3 and sum(Fraction(1, k) for k in w) == 1, w)
        return min(t[i:] + t[:i] for t in (w, w[::-1]) for i in range(len(w)))

    order = rows(INPUT / "order.tsv")
    require([(r["seed"], r["word"]) for r in order] ==
            [(r["pass"], r["cyclic_word"]) for r in words], "pass words")
    seeds = {canonical(r) for r in order}
    dictionary = rows(INPUT / "words.tsv")
    mixed = {canonical(r) for r in dictionary if r["kind"] == "mixed"}
    require(len(dictionary) == 20 and len(mixed) == 19 and len(seeds) == 28
            and mixed == {w for w in seeds if len(set(w)) > 1}, "mixed dictionary")
    require({w[0] for w in seeds - mixed} == {3, 4, 5, 6, 8, 10, 12, 16, 20}, "constants")
    standards = read(INPUT / "standards.json")["families"]
    require([s["id"] for s in standards] == ["prism", "antiprism", "end", "middle"], "series")
    if evidence:
        stars, collars, _ = read(E / "five/search/menu.json")
        prefix = (INPUT / "five-order.txt").read_text(encoding="utf-8").split()
        priority = list(map(int, prefix))
        require((len(stars), len(collars)) == (148, 4862), "five-word menu")
        jobs = set(range(len(collars)))
        require(len(set(priority)) == len(priority) and set(priority) <= jobs, "root order")


def tables(evidence):
    def load(name):
        return rows(R / "tables" / (name + ".csv"))

    families, parts, matrix, words, shapes, cores, later = map(load, [
        "families", "subdivisions", "pass-matrix", "pass-words", "graph-shapes",
        "ordinary-cores", "later-map-ids"])
    word_dictionary(words, evidence)
    totals = matrix.pop()
    passes = [w["pass"] for w in words]
    require(len(families) == len(matrix) == 13 and len(set(passes)) == len(words) == 28, "axes")
    require([int(w["order"]) for w in words] == list(range(1, 29)) and passes[16] == "B", "order")
    require(len(parts) == len({(r["number"], r["construction"], r["parameter"])
                                for r in parts}) == 232 and all(int(r["types"]) > 0 for r in parts), "subdivisions")
    require(len(cores) == len({r["core_id"] for r in cores}) == 7322, "core IDs")
    require(len(shapes) == len({r["shape"] for r in shapes}) == 23, "graph shapes")
    require(len(later) == len({r["map_id"] for r in later}) == 66948, "later IDs")
    require(total(families) == total(parts) == total(matrix) == total(words)
            == int(totals["types"]) == 53319718, "grand total")
    for w in words:
        p = w["pass"]
        require(total(matrix, p) == int(w["types"]) == int(totals[p]), p)
    by_core = Counter((r["ordinary_core_if_applicable"], r["pass"], r["number"])
                      for r in later if r["number"] != "1")
    for r in cores:
        require(sum(int(r[p]) for p in passes[16:]) == int(r["types"]), r["core_id"])
        for p in passes[17:]:
            require(by_core.pop((r["core_id"], p, r["number"]), 0) == int(r[p]), r["core_id"])
    require(not by_core, "unassigned core references")
    for i, (family, line) in enumerate(zip(families, matrix), 1):
        def subset(source):
            return [r for r in source if r["number"] == str(i)]

        require(family["number"] == line["number"] == str(i)
                and family["family"] == line["family"], i)
        require(int(family["types"]) == int(line["types"]) == total(subset(parts))
                == sum(int(line[p]) for p in passes), family["family"])
        for label, ps in (("early", passes[:16]), ("B", ["B"]), ("later", passes[17:])):
            require(int(family[label]) == sum(int(line[p]) for p in ps), (i, label))
        counts = Counter(x["pass"] for x in subset(later))
        require(counts == Counter({p: int(line[p]) for p in passes[17:]}), (i, "later"))
        if i not in (1, 12):
            c = subset(cores)
            require(len(c) == int(family["cores_in_B"]) + int(family["other_cores"])
                    and sum(int(x["B"]) > 0 for x in c) == int(family["cores_in_B"]), (i, "cores"))
            for p in passes[16:]:
                require(total(c, p) == int(line[p]), (i, p))
        if i >= 6 and i != 12:
            require(total(subset(shapes)) == int(family["types"]), (i, "graphs"))
    print("13 families, 28 passes, 232 subdivisions and 53,319,718 finite types reconcile.")
    return ({r["map_id"]: r["pass"] for r in later},
            {r["core_id"]: int(r["B"]) for r in cores if int(r["B"])}, int(totals["B"]))


def pass_b(ordinary, count, evidence):
    folder = R / "17-B"
    bases = codes(folder / "bases.json.gz")
    groups = {"ordinary": codes(folder / "cores.json.gz"), "paired": codes(folder / "paired.json.gz")}
    parents = rows(folder / "parent.tsv")
    counts = rows(folder / "counts.tsv")
    totals = read(folder / "total.json")
    expected = {(k, i) for k, ids in groups.items() for i in range(len(ids))}
    for table in (parents, counts):
        require(len(table) == len(expected) and {(r["kind"], int(r["index"])) for r in table}
                == expected, "B row coverage")
    require({int(p["base"]) for p in parents} == set(range(len(bases))), "B base coverage")
    require(len(bases) == 898 and len(groups["ordinary"]) == len(ordinary) == 6373
            and len(groups["paired"]) == 173, "B cardinalities")
    require(sum(p["kind"] == "paired" for p in parents) == 173, "paired parents")
    for p in parents:
        if p["kind"] == "paired":
            require(groups["paired"][int(p["index"])] == bases[int(p["base"])], p)
    orbits = read(E / "17-B/orbits.json") if evidence else None
    sums = Counter()
    for r in counts:
        k, i, n = r["kind"], int(r["index"]), int(r["types"])
        require(n > 0 and groups[k][i] == r["sha256"], (k, i))
        if k == "ordinary":
            require(ordinary[r["sha256"]] == n, (k, i))
        sums[k] += n
        if evidence:
            data = orbits[k][i]
            require(n == data["types"], (k, i))
            if "fixed" in data:
                fixed = data["fixed"]
                require(len(fixed) == data["group"] > 0 and
                        sum(x if k == "ordinary" else x[2] for x in fixed) == n * len(fixed), (k, i))
            else:
                require(n == 1 and data["eligible"] == 0, (k, i))
    require(sums["ordinary"] == totals["ordinary"] and sums["paired"] == totals["decorated"]
            and sum(sums.values()) == totals["types"] == count, "B totals")
    print(f"B identifiers and totals agree for {count:,} types.")


def five(later):
    folder = R / "five"
    bases, cores, types = [codes(folder / (s + ".json.gz")) for s in ("bases", "cores", "types")]
    summary = read(folder / "families.json")
    ancestry = rows(folder / "ancestry.tsv")
    base_rows = rows(folder / "base-families.tsv")
    require([int(r["type"]) for r in ancestry] == list(range(len(types))), "type order")
    require([int(r["base"]) for r in base_rows] == list(range(len(bases))), "base order")
    parent = {}
    words = Counter()
    finite = Counter()
    descendants = defaultdict(Counter)
    for r, code in zip(ancestry, types):
        c, b, w = int(r["core"]), int(r["base"]), r["first_word"]
        require(parent.setdefault(c, b) == b, "core to base")
        words[w] += 1
        if code in later:
            require(later[code] == ("C" + w if w.isdigit() else w), code)
            descendants[b][w] += 1
            finite[w] += 1
    require(set(parent) == set(range(len(cores))) and set(parent.values()) == set(range(len(bases))),
            "five-word parent coverage")
    require(len(types) - sum(finite.values()) == 6 and words == summary["all"]["by_word"]
            and finite == summary["finite"]["by_word"], "standard exclusions")
    require(sum(finite.values()) == sum(p in {"Z", "A", "C5", "C4", "C3"} for p in later.values()),
            "terminal map IDs")
    for i, r in enumerate(base_rows):
        require(sum(descendants[i].values()) == int(r["finite_types"]) and
                all(descendants[i][w] == int(r[w]) for w in words), ("five-word base", i))
    print(f"Five words give {len(types):,} records, including six standards.")


def large_maps(later):
    for label, name, field, excluded in [
            ("C10", "21-C10", "key", None), ("C8", "22-C8", "type", "standard_family"),
            ("C6", "23-C6", "id", "standard")]:
        seen = set()
        standards = 0
        with gzip.open(R / name / "types.jsonl.gz", "rt", encoding="utf-8") as stream:
            if label == "C10":
                header = json.loads(next(stream))
                marks = 0
            for line in stream:
                r = json.loads(line)
                if excluded and r[excluded]:
                    standards += 1
                    continue
                if label == "C10":
                    require(key(r["darts"]) == r[field], r[field])
                    marks += sum(r["belts"].values())
                require(r[field] not in seen, r[field])
                seen.add(r[field])
        if label == "C10":
            require(len(seen) == header["types"] and marks == header["physical_decagons"], label)
        else:
            require(standards == 4, label)
        require(seen == {k for k, p in later.items() if p == label}, label)
        print(f"{label} agrees on {len(seen):,} finite map identifiers.")


def compare_run(run, later):
    """Regression only. Neither generation nor fresh verification calls this comparison."""
    import sys

    sys.path.insert(0, str(ROOT / "proof"))
    from maps import canonical

    report = read(run / "receipt.json")
    require(report["task"] == "all", "combined run")
    passes = rows(run / "results/passes.tsv")
    words = rows(R / "tables/pass-words.csv")
    order = rows(INPUT / "order.tsv")
    totals = {}
    early = {}
    remaining = dict(later)
    for index, (entry, source, label) in enumerate(zip(passes, words, order, strict=True), 1):
        name = entry["pass_id"]
        n = int(entry["finite_types"])
        require(name == label["pass_id"] and label["seed"] == source["pass"], "pass label")
        require(n == int(source["types"]) and name not in totals, (name, "count"))
        totals[name] = n
        if source["pass"] == "B":
            continue
        count = 0
        with gzip.open(run / "results" / name / "types.jsonl.gz", "rt", encoding="ascii") as f:
            for line in f:
                row = json.loads(line)
                code = tuple(map(tuple, row["darts"]))
                identifier = key(code)
                require(identifier == row["id"], name)
                if index <= 16:
                    require(code not in early, (name, "duplicate"))
                    early[code] = label["seed"]
                else:
                    require(remaining.pop(identifier, None) == label["seed"], (name, identifier))
                count += 1
        require(count == n, (name, "map stream"))
    require(not remaining, "all later map identifiers")
    require(totals == report["passes"] and sum(totals.values()) == report["finite_types"], "balance")

    # Parse the JSON literal without executing the JavaScript.
    text = (ROOT / "atlas/site/prisms-data.js").read_text(encoding="utf-8")
    data = json.loads(text.split("=", 1)[1].strip().removesuffix(";"))
    for item in data["types"]:
        code = canonical([list(zip(r, w, strict=True))
                          for r, w in zip(item["faces"], item["angles"], strict=True)])
        require(early.pop(code, None) == item["seed"], ("early", item["id"]))
    require(not early, "all earlier maps")

    part = run / "parts/B/results/17-B"
    for name in ("bases.json.gz", "paired.json.gz", "cores.json.gz", "total.json"):
        require(read(part / name) == read(R / "17-B" / name), name)
    for name in ("parent.tsv", "counts.tsv"):
        require(rows(part / name) == rows(R / "17-B" / name), name)
    print(f"Combined run agrees on {len(passes)} passes, {len(data['types']):,} early maps, "
          f"{len(later):,} later identifiers and all six B records.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", action="store_true", help="also verify evidence digests and B fixed-count arithmetic")
    parser.add_argument("--compare", type=Path, help="compare a combined run to this deposit and the Atlas")
    args = parser.parse_args()
    if args.compare is not None and not (ROOT / "atlas/site/prisms-data.js").is_file():
        parser.error("Atlas comparison requires the full checkout. From its root run git submodule update --init -- atlas/site")
    inventory(R, 22)
    if args.evidence:
        inventory(E, 81)
        require(read(E / "five/undecided.json.gz") == [] and
                read(E / "five/search/coverage.json")["open_roots"] == 0, "recorded open cases")
    later, ordinary, count = tables(args.evidence)
    pass_b(ordinary, count, args.evidence)
    five(later)
    large_maps(later)
    if args.compare is not None:
        compare_run(args.compare, later)
    print("Snapshot consistent. Search completeness and geometric realizability are outside this check.")


if __name__ == "__main__":
    main()
