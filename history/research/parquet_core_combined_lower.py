"""Thirteen archive maps requiring twelve hosts under all allowable site encodings."""
from collections import defaultdict
from itertools import combinations
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from parquet_core_flexible_lower import ARCHIVE, ROOT, all_encodings
from parquet_seed_owner_covers import canonicalize


# These prefixes uniquely identify the witness maps in the two input registers.
WITNESSES = {"000126", "025a9c", "0cbe4f", "277979", "694ed0", "34861c", "0ec03a",
             "a0699d", "02066f", "372f60", "cfdcda", "85fa25", "89df3b"}
OUTPUT = ROOT / 'output/parquet-core-seed-search/flexible-lower-twelve.json'


def run():
    rows = {}
    with ZipFile(ARCHIVE) as archive, TemporaryDirectory() as folder:
        work = Path(folder)
        for source in ("pentagons", "pfree"):
            with gzip.GzipFile(fileobj=archive.open(f"ports/{source}.jsonl.gz")) as stream:
                for row in map(json.loads, stream):
                    key = row["id"]
                    if key[:6] in WITNESSES:
                        assert key[:6] not in rows
                        result = all_encodings(row["faces"])
                        result["id"] = key
                        codes = canonicalize(result.pop("bare_graph6"))
                        possible = set(codes.values())
                        assert len(possible) == 1
                        result["core_graph6"] = possible.pop()
                        rows[key[:6]] = result
        assert rows.keys() == WITNESSES
        cores = sorted({r["core_graph6"] for r in rows.values()})
        (work / "cores.g6").write_text("\n".join(cores) + "\n")
        for name in ("cover_tri.cpp", "triangulations-can.g6"):
            (work / name).write_bytes(archive.read("ports/" + name))
        subprocess.run(["c++", "-std=c++17", "-O3", "cover_tri.cpp", "-o", "match"], cwd=work, check=True)
        lines = subprocess.check_output(["./match", "cores.g6", "triangulations-can.g6"], cwd=work, text=True).splitlines()
        hits = defaultdict(set)
        assert len(lines) == 7595
        for line in lines:
            host, *indices = line.split()
            for j in indices:
                hits[cores[int(j)]].add(host)
    sets = {key: hits[row["core_graph6"]] for key, row in rows.items()}
    assert all(sets.values())
    compatible = {(i, j): len(sets[i] & sets[j]) for i, j in combinations(sorted(sets), 2) if sets[i] & sets[j]}
    three = sorted({key for pair in compatible for key in pair})
    assert len(three) == 3 and len(compatible) == 3 and not set.intersection(*(sets[k] for k in three))
    isolated = sorted(sets.keys() - set(three))
    assert len(isolated) == 10
    for key in sets:
        rows[key]["eligible_hosts"] = sorted(sets[key])
    report = dict(lower_bound=12, isolated_maps=isolated, overlapping_maps=three,
                  pair_intersections={" ".join(pair): size for pair, size in compatible.items()},
                  triple_intersection=0, types=rows)
    OUTPUT.write_text(json.dumps(report, indent=2) + "\n")
    print("Ten independent hosts plus two for", three)
    print("Pairwise common host counts", report["pair_intersections"], "triple", 0)


if __name__ == "__main__":
    run()
