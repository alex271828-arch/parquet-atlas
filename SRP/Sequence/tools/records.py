"""Check or unpack the Sequence 1.2 reference run using the standard library."""
import argparse
import csv
import gzip
import json
import shutil
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from srp.coordinates import inputs
from srp.coordinates.export import documents, materialize
from srp.swift.swift import Surface, plan, survivors

CENSUS = ROOT / "output/census"
FILTER = ROOT / "output/filter"
SWIFT = ROOT / "output/swift"
COORDS = ROOT / "output/coordinates"
PASSES = (11, 9, 7, 10, 8, 6, 5, 4, 3)


def check(ok, where):
    if not ok:
        raise ValueError(f"Record mismatch in {where}")


def read(path, expected=None):
    data = path.read_bytes()
    check(expected is None or sha256(data).hexdigest() == expected, path)
    return json.loads(data)


def stages():
    """Connect the Census receipts to the three nested survivor lists."""
    census = read(CENSUS / "complete.json")
    run = read(CENSUS / "run.json")
    full = read(FILTER / "complete.json")
    selection = read(FILTER / "selection.json", full["selection"])
    check(run["run_id"] == selection["census"] == census["run_id"]
          and run["plan"] == census["plan"] and tuple(selection["passes"]) == PASSES, "runs")
    for group in (run["sources"], selection["files"]):
        for file, expected in group.items():
            check(sha256((ROOT / file).read_bytes()).hexdigest() == expected, file)
    read(CENSUS / "receipts/ambient.json", census["receipts"]["ambient"])
    counts = {}
    for n in PASSES:
        key = f"pass-{n:02d}"
        info = selection["inputs"][key]
        check(info["receipt_sha256"] == census["receipts"][key], key)
        receipt = read(CENSUS / "receipts" / (key + ".json"), info["receipt_sha256"])
        report = receipt["report"]
        check(info["sha256"] == report["catalogue_sha256"] and report["enumeration_exhausted"]
              and info["records"] == report["candidates"] and report["pass_number"] == n
              and info["run_id"] == receipt["run_id"] == census["run_id"], key)
        ref = full["reports"][str(n)]
        summary = read(FILTER / key / "summary.json", ref["summary_sha256"])
        check(summary["run_id"] == ref["run_id"] and summary["census_run_id"] == census["run_id"], key)
        counts[n] = [report["candidates"]]
        parents = None
        for stage in ("F", "FE", "FDE"):
            stem = str(n) + stage
            meta = read(FILTER / key / (stem + ".json"))
            path = FILTER / key / (stem + ".jsonl")
            opener = open if stage == "FDE" else gzip.open
            if stage != "FDE":
                path = path.with_suffix(".jsonl.gz")
            h = sha256()
            ids = {}
            previous = 0
            with opener(path, "rb") as rows:
                for i, raw in enumerate(rows, 1):
                    h.update(raw)
                    item = json.loads(raw)
                    cid = item["candidate_id"]
                    check(cid not in ids and item[stem] == f"{stem}{i}", stem)
                    if parents is not None:
                        j = parents[cid]
                        check(j > previous and item[parent] == f"{parent}{j}", cid)
                        previous = j
                    ids[cid] = i
            check(h.hexdigest() == meta["sha256"] and meta["parents"] == counts[n][-1]
                  and len(ids) == meta["retained"] == ref["counts"][stage], stem)
            counts[n].append(len(ids))
            parents, parent = ids, stem
    totals = list(map(sum, zip(*counts.values())))
    check(totals == [4581607, 162417, 20244, 8955]
          and totals[1:] == [full["totals"][s] for s in ("F", "FE", "FDE")], totals)
    return counts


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


def decisions(dest):
    """Recompute the markings and check coverage accounting for each decision."""
    summary = read(SWIFT / "summary.json")
    read(FILTER / "complete.json", summary["filter_receipt_sha256"])
    hashes = (SWIFT / "RESULTS.sha256").read_bytes()
    check(sha256(hashes).hexdigest() == summary["results_index_sha256"], "decision index")
    index = {}
    for line in hashes.decode().splitlines():
        h, filename = line.split("  ", 1)
        check(filename not in index, filename)
        index[filename] = h
    specs = read(SWIFT / "manifest.json")
    with (SWIFT / "catalogue.csv").open(newline="") as f:
        catalogue = list(csv.DictReader(f))
    if dest:
        (dest / "inputs").mkdir()
        (dest / "results").mkdir()
        for name in ("manifest.json", "RESULTS.sha256"):
            shutil.copyfile(SWIFT / name, dest / name)
    maps = []
    by_pass, by_k = {}, {}
    with ZipFile(SWIFT / "results.zip") as archive:
        check(len(archive.namelist()) == len(index) == 8955
              and set(archive.namelist()) == {"results/" + f for f in index}, "decision coverage")
        for (m, row), spec, csvrow in zip(survivors(FILTER, "all"), specs, catalogue, strict=True):
            name = m.case + ".json"
            data = archive.read("results/" + name)
            check(sha256(data).hexdigest() == index[name], name)
            r = json.loads(data)
            check(spec == dict(case=m.case, candidate_id=m.candidate_id, input_sha256=m.input_sha256)
                  and all(r[key] == v for key, v in plan(Surface(m)).items()), name)
            check(all(str(r[key]) == csvrow[key] for key in
                      ("case", "candidate_id", "k", "engine_schema", "status", "proper_count")), name)
            search(r)
            original = m.input_sha256, list(m.labels), m.dense(), m.case
            maps.append(inputs._normalize(r, {m.candidate_id: original}))
            for group, key in ((by_pass, max(map(len, m.cycles))), (by_k, r["k"])):
                counts = group.setdefault(str(key), Counter(COMPLETE=0, EMPTY=0))
                counts.update(maps=1, realizations=r["proper_count"])
                counts[r["status"]] += 1
            if dest:
                (dest / "inputs" / name).write_bytes(row)
                (dest / "results" / name).write_bytes(data)
    check(by_pass == summary["passes"] and by_k == summary["by_hinge_count"], "Swift counts")
    check(summary["totals"] == dict(maps=8955, EMPTY=8602, COMPLETE=353,
                                    realizations=1446, OPEN=0, errors=0), "Swift totals")
    return maps, by_pass


def coordinates(maps, dest):
    """Bind each table to its exact input and regenerate both indexes and the viewer."""
    tables = {}
    for m in read(COORDS / "coordinates.json"):
        for t in m["realizations"]:
            name = t["identifier"]
            check(name not in tables, name)
            tables[name] = t
    check(len(tables) == 1446 and read(COORDS / "selection.json") == inputs.selection(maps),
          "coordinate selection")
    for m in maps:
        for body in m["realizations"]:
            meta = inputs.table_job(m, body, None).metadata
            t = tables[meta["identifier"]]
            check(all(t[k] == v for k, v in meta.items())
                  and t["table_sha256"] == inputs.digest({k:v for k,v in t.items() if k != "table_sha256"}),
                  t["identifier"])
    _, files = documents(materialize(maps, tables))
    for file, text in files.items():
        check((COORDS / file).read_bytes() == text.encode(), file)
    if dest:
        (dest / "tables").mkdir(parents=True)
        for name in [*files, "selection.json"]:
            shutil.copyfile(COORDS / name, dest / name)
        for name, table in tables.items():
            (dest / "tables" / (name + ".json")).write_text(json.dumps(table, indent=2) + "\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--extract", type=Path, help="also restore Swift and Coordinates in a new directory")
    out = cli.parse_args().extract
    if out:
        out.mkdir(parents=True, exist_ok=False)
    counts = stages()
    maps, by_pass = decisions(out)
    coordinates(maps, out / "coordinates" if out else None)
    print("Pass    Census        F       FE     FDE    EMPTY  COMPLETE  Proper")
    for n, row in counts.items():
        s = by_pass[str(n)]
        print("{:4} {:9,} {:8,} {:8,} {:7,} {:8,} {:9,} {:7,}".format(
            n, *row, s["EMPTY"], s["COMPLETE"], s["realizations"]))
    print("Checked 8,955 decisions and 1,446 coordinate tables.")
