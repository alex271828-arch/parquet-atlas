"""Check the reference records or prepare inputs for Universal Swift.

The check verifies linkage, counts, markings and certificate accounting.
Use Universal Swift --replay for the geometric search.
"""
import argparse
import csv
import gzip
import json
import sys
import shutil
import zipfile
from collections import Counter
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CENSUS = ROOT / "output/srp-census-2.0/run-002"
FILTER = ROOT / "output/srp-filter-2.1/run-001"
SWIFT = ROOT / "output/universal-swift/all-002"
PASSES = (11, 9, 7, 10, 8, 6, 5, 4, 3)
sys.path.insert(0, str(ROOT / "software/universal-swift"))
from hinges import classify


def digest(data):
    return sha256(data).hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read(path, expected=None):
    data = path.read_bytes()
    if expected:
        check(digest(data) == expected, path)
    return json.loads(data)


def checksums(path):
    result = {}
    for line in path.read_text().splitlines():
        h, name = line.split("  ", 1)
        check(name not in result, name)
        result[name] = h
    return result


def cases(folder, numbers=PASSES):
    """Read each one-based FDE row in its original byte representation."""
    seen = set()
    for n in numbers:
        path = folder / f"pass-{n:02d}"
        stem = f"{n}FDE"
        raw = (path / (stem + ".jsonl")).read_bytes()
        meta = read(path / (stem + ".json"))
        lines = raw.splitlines()
        check(meta["published"] and meta["stage"] == "FDE"
              and meta["retained"] == len(lines) and digest(raw) == meta["sha256"], stem)
        for i, line in enumerate(lines, 1):
            name = f"{stem}{i}"
            item = json.loads(line)
            faces = item["faces"]
            cid = digest(repr((-1, tuple(map(tuple, faces)))).encode())
            check(item[stem] == name and cid == item["candidate_id"]
                  and max(map(len, faces)) == n and cid not in seen, name)
            seen.add(cid)
            yield n, name, cid, line, faces


def extract(args):
    if args.with_coordinates and (args.case or args.passes or args.inputs_only or args.filter):
        raise ValueError("--with-coordinates requires the entire reference run")
    if args.filter and not args.inputs_only:
        raise ValueError("Use --inputs-only with a new Filter calculation")
    wanted = set(args.case or [])
    items = [row for row in cases(args.filter or FILTER, args.passes or PASSES)
             if not wanted or row[1] in wanted]
    check(items and wanted <= {row[1] for row in items}, "Unknown or empty selection")
    path = args.destination
    path.mkdir(parents=True, exist_ok=False)
    (path / "inputs").mkdir()
    for _, name, _, line, _ in items:
        (path / "inputs" / (name + ".json")).write_bytes(line)
    if not args.inputs_only:
        (path / "results").mkdir()
        hashes = checksums(SWIFT / "RESULTS.sha256")
        with zipfile.ZipFile(SWIFT / "results.zip") as archive:
            for _, name, cid, line, _ in items:
                key = f"results/{name}.json"
                data = archive.read(key)
                r = json.loads(data)
                check(digest(data) == hashes[key] and r["input_sha256"] == digest(line)
                      and r["candidate_id"] == cid and r["case"] == name, key)
                (path / key).write_bytes(data)
    if args.with_coordinates:
        src = ROOT / "output/swift-coordinates/all-002"
        dest = path / "coordinates"
        (dest / "tables").mkdir(parents=True)
        for file in ("coordinates.json", "coordinates.html", "catalogue.csv",
                     "realizations.csv", "summary.json", "selection.json"):
            shutil.copyfile(src / file, dest / file)
        # Restore exactly the individual JSON files consumed by audit.py.
        names = {row[1] for row in items}
        for m in read(src / "coordinates.json"):
            check(m["case"] in names, m["case"])
            for b in m["realizations"]:
                index = b["swift_id"]
                check(type(index) is int and index > 0, index)
                name = f"{m['case']}-{index}.json"
                with (dest / "tables" / name).open("x") as f:
                    f.write(json.dumps(b, indent=2, allow_nan=False) + "\n")
    noun = "case" if len(items) == 1 else "cases"
    print(f"Prepared {len(items):,} {noun} in {path}")


# These coverage identities also formed part of the original Swift audit.
def search(r):
    name, k = r["case"], r["k"]
    c = r["certificate"]
    engine = r["engine_schema"]
    if k == 0:
        check(
            engine == "swift-zero-experiment-v1"
            and c["route"] == "folds"
            and c["interval_screen"],
            name,
        )
        return
    s = c["coverage"]
    check(s["unresolved"] == 0, name)
    if engine == "swift-one-interval-v1":
        check(
            k == 1
            and s["closed_cells"] * 2 == s["cells"] + 2
            and not s.get("work_limit")
            and r["details"]["attempts"][-1]["closed"],
            name,
        )
        return
    check(
        engine
        == {
            1: "swift-one-signed-interval-v1",
            2: "swift-two-signed-interval-v3",
            3: "swift-three-signed-interval-v2",
        }[k],
        name,
    )
    check(
        s["covered"] == 1
        and s["children"] + 1 == s["nodes"]
        and 2 * s["branches"] <= s["children"]
        and s["lifted"] + 2 * s["bisections"] == s["refinements"]
        and s["nodes"] + s["bisections"] <= c["node_limit"]
        and s["terminals"] == len(c["terminal_order"]) <= s["lifted"] + s["bisections"],
        name,
    )
    counts = Counter(c["terminal_order"])
    check(
        counts == c["terminal_checks"]
        and set(counts) <= {"IMPROPER", "ROOT", "EMPTY"}
        and bool(counts["ROOT"]) == bool(r["proper_count"]),
        name,
    )


def summarize(rows):
    return {
        "count": len(rows),
        "status": Counter(r["status"] for r in rows),
        "proper_classes": sum(r["proper_count"] for r in rows),
    }



def filter_counts():
    """Connect Census receipts to Filter and its three survivor lists."""
    root = read(CENSUS / "complete.json")
    full = read(FILTER / "complete.json")
    selection = read(FILTER / "selection.json", full["selection"])
    check(selection["census"] == root["run_id"] and tuple(selection["passes"]) == PASSES,
          "Pass selection")
    read(CENSUS / "receipts/ambient.json", root["receipts"]["ambient"])
    counts = {}
    for n in PASSES:
        key = f"pass-{n:02d}"
        info = selection["inputs"][key]
        receipt = read(CENSUS / "receipts" / (key + ".json"), root["receipts"][key])
        r = receipt["report"]
        check(info["receipt_sha256"] == root["receipts"][key]
              and info["sha256"] == r["catalogue_sha256"]
              and info["records"] == r["candidates"] and r["enumeration_exhausted"]
              and info["run_id"] == receipt["run_id"] == root["run_id"], key)
        folder = FILTER / key
        ref = full["reports"][str(n)]
        s = read(folder / "summary.json", ref["summary_sha256"])
        check(s["complete"] and s["pass_number"] == n and s["run_id"] == ref["run_id"]
              and s["census_run_id"] == root["run_id"] and s["completed_through"] == "FDE", key)
        row = [r["candidates"]]
        parents = None
        for stage in ("F", "FE", "FDE"):
            stem = str(n) + stage
            meta = read(folder / (stem + ".json"))
            check(meta["published"] and meta["stage"] == stage
                  and all(meta[k] == v for k, v in s["stages"][stage].items())
                  and meta["parents"] == meta["processed"] == row[-1]
                  and meta["retained"] + meta["excluded"] == row[-1]
                  and sum(meta["reasons"].values()) == row[-1], stem)
            path = folder / (stem + ".jsonl")
            if stage == "FDE":
                data = path.read_bytes()
            else:
                data = gzip.decompress(Path(str(path)+".gz").read_bytes())
            check(digest(data) == meta["sha256"], path)
            ids = {}
            for i, raw in enumerate(data.splitlines(), 1):
                item = json.loads(raw)
                cid = item["candidate_id"]
                check(cid not in ids and item[stem] == f"{stem}{i}", stem)
                if parents is not None:
                    check(cid in parents and item[prev] == parents[cid], cid)
                ids[cid] = item[stem]
            check(len(ids) == meta["retained"] == ref["counts"][stage], stem)
            row.append(len(ids))
            parents, prev = ids, stem
        counts[n] = row
    totals = [sum(x) for x in zip(*counts.values())]
    check(totals == [4581607, 162418, 20245, 8955]
          and totals[1:] == [full["totals"][s] for s in ("F","FE","FDE")], totals)
    return counts


def verify():
    counts = filter_counts()
    summary = read(SWIFT / "summary.json")
    check(summary["filter_receipt"] == digest((FILTER / "complete.json").read_bytes())
          and summary["source_sha256"] == digest((SWIFT / "SOURCE.sha256").read_bytes())
          and summary["errors"] == summary["open"] == 0, "Swift summary")
    manifest = read(SWIFT / "manifest.json")
    inputs = checksums(SWIFT / "INPUTS.sha256")
    results = checksums(SWIFT / "RESULTS.sha256")
    with (SWIFT / "catalogue.csv").open(newline="") as f:
        catalogue = list(csv.DictReader(f))
    records = []
    with zipfile.ZipFile(SWIFT / "results.zip") as z:
        check(len(z.namelist()) == len(results) == len(inputs) == 8955
              and set(z.namelist()) == set(results), "Decision coverage")
        for item, spec, row in zip(cases(FILTER), manifest, catalogue, strict=True):
            n, name, cid, raw, faces = item
            key = f"results/{name}.json"
            data = z.read(key)
            check(digest(data) == results[key] and digest(raw) == inputs[f"inputs/{name}.json"], name)
            r = json.loads(data)
            mark = classify(faces)
            check(spec == dict(candidate_id=cid, case=name, input_sha256=digest(raw), k=mark["k"])
                  and all(r[k] == v for k, v in spec.items()) and mark == r["marking"], name)
            bodies = r["realizations"]
            interior = [len(b["interior_vertices"]) for b in bodies]
            check(r["global_search_complete"] and r["unit_edge_length"] == 1
                  and r["proper_count"] == len(bodies) and interior == sorted(interior)
                  and r["status"] == ("COMPLETE" if bodies else "EMPTY")
                  and all(b["proper_embedding"] and b["kernel_nonempty"] for b in bodies), name)
            check(row["current_case"] == name and int(row["pass_number"]) == n
                  and all(str(r[k]) == row[k] for k in
                          ("k", "candidate_id", "engine_schema", "schema", "status", "proper_count")), name)
            search(r)
            records.append(dict(pass_number=n, **{k:r[k] for k in
                           ("k","status","engine_schema","proper_count")}))
    check(summarize(records) == summary["all_maps"]
          and Counter(r["engine_schema"] for r in records) == summary["by_engine"], "Swift totals")
    for field, group in (("pass_number","by_pass"), ("k","by_k")):
        splits = {str(i):summarize([r for r in records if r[field] == i])
                  for i in {r[field] for r in records}}
        check(splits == summary[group], group)
    print("Pass    Census        F       FE     FDE    EMPTY  COMPLETE  Proper")
    for n, stages in counts.items():
        m = summary["by_pass"][str(n)]
        cols = [n, *stages, m["status"].get("EMPTY", 0), m["status"]["COMPLETE"], m["proper_classes"]]
        print("{:4} {:9,} {:8,} {:8,} {:7,} {:8,} {:9,} {:7,}".format(*cols))
    check(summary["all_maps"] ==
          {"count": 8955, "status":{"EMPTY":8602,"COMPLETE":353}, "proper_classes":1446}, "Overall coverage")
    print("Verified records for 8,955 Swift decisions and 1,446 proper realizations.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="command", required=True)
    sub.add_parser("check", help="check all reference records")
    get = sub.add_parser("extract", help="create a fresh directory of inputs and, by default, decisions")
    get.add_argument("destination", type=Path)
    get.add_argument("--case", action="append", help="a case such as 3FDE1 (repeatable)")
    get.add_argument("--pass", dest="passes", type=int, choices=PASSES, action="append")
    get.add_argument("--inputs-only", action="store_true", help="omit reference decisions for a fresh solve")
    get.add_argument("--with-coordinates", action="store_true",
                     help="restore all coordinate tables for the separate audit")
    get.add_argument("--filter", type=Path, help="another Filter root, requires --inputs-only")
    args = cli.parse_args()
    if args.command == "check":
        verify()
    else:
        extract(args)
