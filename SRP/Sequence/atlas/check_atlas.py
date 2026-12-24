#!/usr/bin/env python3
"""Match the deposited Sequence run to Atlas 1.62 by map and realization."""

import argparse
import csv
import hashlib
import io
import json
import sys
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from vertex_configuration import vertex_configuration

ATLAS = ROOT / "output/atlas-1.62"
CATALOGUE = ROOT / "output/swift/catalogue.csv"
COORDINATES = ROOT / "output/coordinates/coordinates.json"
IDS = ATLAS / "identifiers.csv"

EXTRA_EMPTY = "b4f4226a22d8296b9f9263ce79ada298452da0dac6e972a51da7ce542853d487"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_atlas():
    raw = (ATLAS / "SRP Atlas.html").read_bytes()
    meta = json.loads((ATLAS / "summary.json").read_bytes())
    check(hashlib.sha256(raw).hexdigest() == meta["html_sha256"], "Atlas hash mismatch")
    data = json.loads(raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0])
    shapes = list(data["shapes"])
    check(len(shapes) == 335, "Finite map count")
    for family in data["infinite_families"]:
        shapes.extend(family["members"])
    return shapes, data["empty_cases"]


def compare(shapes, empty):
    with CATALOGUE.open(encoding="utf-8", newline="") as f:
        decisions = list(csv.DictReader(f))
    by_id = {m["candidate_id"]: m for m in decisions}
    check(len(by_id) == len(decisions) == 8955, "Decision count or duplicate map")
    old = set(empty)
    check(len(old) == 8601 and EXTRA_EMPTY not in old, "Original EMPTY count")
    current = {cid for cid, d in by_id.items() if d["status"] == "EMPTY"}
    check(current == old | {EXTRA_EMPTY}, "Unexpected change to EMPTY cases")
    check(by_id[EXTRA_EMPTY]["case"] == "5FDE5397", "Unexpected additional case ID")

    ids, local = set(), set()
    rows = []
    check(len(shapes) == 353 and {s["candidate_id"] for s in shapes} == set(by_id) - current,
          "COMPLETE map IDs differ")
    with ZipFile(CATALOGUE.with_name("results.zip")) as results:
        paths = {f"results/{d['case']}.json" for d in decisions}
        check(len(results.namelist()) == len(paths) == len(decisions)
              and set(results.namelist()) == paths, "Incomplete or duplicate Swift archive")
        for cid in current:
            d = by_id[cid]
            case = d["case"]
            expected = empty.get(cid, {"pass_number": "5", "k": 0})
            m = json.loads(results.read(f"results/{case}.json"))
            check(m["candidate_id"] == cid and m["case"] == case and m["global_search_complete"]
                  and m["status"] == "EMPTY" and not m["realizations"]
                  and int(d["proper_count"]) == m["proper_count"] == 0
                  and case.split("FDE")[0] == expected["pass_number"]
                  and int(d["k"]) == m["k"] == expected["k"], f"EMPTY data for {case}")
        for s in shapes:
            cid = s["candidate_id"]
            d = by_id[cid]
            case = d["case"]
            m = json.loads(results.read(f"results/{case}.json"))
            labels = s["vertex_order"]
            faces = tuple(tuple(labels[v] for v in face) for face in s["faces"])
            check(hashlib.sha256(repr((-1, faces)).encode()).hexdigest() == cid, f"Faces for {case}")
            check(m["candidate_id"] == cid and m["case"] == case and m["global_search_complete"]
                  and d["status"] == m["status"] == s["status"] == "COMPLETE"
                  and case.split("FDE")[0] == s["pass_number"] and int(d["k"]) == m["k"] == s["k"]
                  and m["input_labels"] == labels and m["unit_edge_length"] == s["unit_edge_length"] == 1,
                  f"Map {case}")
            check(vertex_configuration(s["faces"], len(labels)) == s["vertex_configuration"],
                  f"Vertex configuration for {case}")
            bodies = {b["id"]: b for b in m["realizations"]}
            check(len(bodies) == len(m["realizations"]) == len(s["realizations"])
                  == int(d["proper_count"]) == m["proper_count"], f"Multiplicity for {case}")
            previous = -1
            for r in s["realizations"]:
                name = r["identifier"]
                stored = r["swift"].copy()
                index = stored.pop("swift_id")
                for key in ("identifier", "to_atlas_labels"):
                    del stored[key]
                stored["id"] = index
                check(stored == bodies.pop(index) and r["interior_vertices"] == stored["interior_vertices"],
                      f"Swift realization for {name}")
                identifier = f"{case}-{index}"
                check(name not in ids and identifier not in local, f"Duplicate {name}")
                ids.add(name)
                local.add(identifier)
                count = len(r["interior_vertices"])
                check(previous <= count, f"Atlas realization order for {name}")
                previous = count
                rows.append((name, cid, index, case, identifier, count))
    check(len(rows) == 1446, "Realization count")
    text = io.StringIO()
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(["atlas_id", "candidate_id", "swift_id", "case", "coordinate_id", "interior_count"])
    writer.writerows(rows)
    return text.getvalue(), {row[0]: row[4] for row in rows}


def check_coordinates(shapes, names, coordinates):
    maps = json.loads(coordinates.read_bytes())
    tables = {m["candidate_id"]: m for m in maps}
    check(len(tables) == len(maps) == len(shapes), "Coordinate map count")
    for s in shapes:
        cid = s["candidate_id"]
        m = tables[cid]
        check(m["status"] == "COMPLETE" and m["faces"] == s["faces"]
              and m["input_labels"] == s["vertex_order"] and m["unit_edge_length"] == 1,
              f"Coordinate map {cid}")
        bodies = {b["swift_id"]: b for b in m["realizations"]}
        check(len(bodies) == len(m["realizations"]) == len(s["realizations"]) == m["proper_count"],
              f"Number of coordinate tables for {cid}")
        for r in s["realizations"]:
            name = r["identifier"]
            b = bodies.pop(r["swift"]["swift_id"])
            check(b["identifier"] == names[name] and b["candidate_id"] == cid
                  and b["case"] == m["case"] and b["input_labels"] == m["input_labels"]
                  and b["exact"] and b["unit_edge"] and b["interior_vertices"] == r["interior_vertices"],
                  f"Coordinate metadata for {name}")
            for key in ("quality", "unit_edge", "exact", "frame", "constants", "vertices"):
                check(b[key] == r["exact_coordinate_display"][key], f"Coordinate field {key} for {name}")
    print("Verified 1,446 unit-edge coordinate tables.")


def check_mirrors(shapes):
    from atlas_mirrors import add_mirror_identifiers

    records = [r for s in shapes for r in s["realizations"]]
    stored = [r.pop("mirror_identifier", None) for r in records]
    add_mirror_identifiers({"shapes": shapes})
    check(stored == [r.get("mirror_identifier") for r in records], "Mirror pairs differ")
    check(sum(bool(x) for x in stored) == 504, "Mirror pair count")
    print("Verified 252 mirror pairs.")


def cut_signature(cut):
    pairs = [cut["pieces"], *cut.get("alternative_pieces", [])]
    targets = [[piece["atlas_ids"] for piece in pair] for pair in pairs]
    return cut["cycle"], cut["sides"], cut["cap_tilings"], targets


def check_cuts(shapes, selected):
    from srp_cuts import enumerate_cuts
    from srp_piece_match import PieceMatcher

    matcher = PieceMatcher({"shapes": shapes})
    found = total = 0
    for s in shapes:
        for r in s["realizations"]:
            name = r["identifier"]
            if selected != "all" and name != selected:
                continue
            raw = {"identifier": name, "cuts": enumerate_cuts(s, r)}
            cuts = matcher.match_cuts(s, r, raw)["cuts"]
            atlas = r["composition"]
            check(atlas["classification"] == ("composite" if cuts else "elementary")
                  and list(map(cut_signature, cuts)) == list(map(cut_signature, atlas["cuts"])),
                  f"Cut data for {name}")
            found += 1
            total += len(cuts)
    check(found > 0, f"Unknown Atlas ID {selected}")
    print(f"Verified cuts for {selected} ({total} in total).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--coordinates", type=Path, default=COORDINATES)
    source.add_argument("--swift-only", action="store_true", help="skip the coordinate table comparison")
    parser.add_argument("--write-ids", type=Path, help="export the verified correspondence to CSV")
    parser.add_argument("--mirrors", action="store_true", help="repeat the numerical reflection test")
    parser.add_argument("--cuts", metavar="ID", help="repeat cut and piece matching for an Atlas ID or 'all'")
    parser.add_argument("--volumes", type=Path, help="compare formulas, decimals and MathML from volumes_run.py")
    args = parser.parse_args()
    shapes, empty = read_atlas()
    text, names = compare(shapes, empty)
    if not args.write_ids:
        check(IDS.read_text(encoding="utf-8") == text, "Identifier file differs")
    print("Verified 353 COMPLETE maps and 1,446 Swift realizations. One additional EMPTY map in pass 5.")
    if not args.swift_only:
        check_coordinates(shapes, names, args.coordinates)
    if args.volumes:
        values = json.loads(args.volumes.read_bytes())
        check(set(values) == set(names.values()), "Volume IDs differ")
        for s in shapes:
            for r in s["realizations"]:
                v = values[names[r["identifier"]]]
                check(v == r["volume_exact"], f"Volume for {r['identifier']}")
        print("Verified 1,446 volume expressions, decimal values and MathML.")
    if args.mirrors:
        check_mirrors(shapes)
    if args.cuts:
        check_cuts(shapes, args.cuts)
    if args.write_ids:
        args.write_ids.write_bytes(text.encode())


if __name__ == "__main__":
    main()
