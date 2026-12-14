"""Eight archive maps with pairwise disjoint sets of 12-vertex triangulation hosts.

All pentagons must be sites. Try every subset of rectangle sites, singletons at
every remaining vertex, and independent ownership of every shared corner. The
eight maps have at most two rectangles apiece, so direct enumeration suffices.
"""
from collections import defaultdict
from itertools import combinations, product
import gzip
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"
OUTPUT = ROOT / "output/parquet-core-seed-search/flexible-lower-eight.json"
MAP_IDS = (
    "0001264bb1e1ecba15cb8f4fb656447c7f7aa561b51535f9ee8a965a2d6c4dc9",
    "025a9ce4ffed9945a1f3fac8206bd1131e89d5d55930679eca6744cdc5ff4cd2",
    "0cbe4faa80345a32a1d10eb4ec3ed77492d32c97afea0e8284af132e55c6cf90",
    "277979d0710b93ca25ae3078fa8b690211bc2a940e78ada90908262acc19107b",
    "34861c52e8ed6b727473a3152cbb24fad74ad1321860b4071fc2c556cb556957",
    "0ec03ae292062311773d20c150e2c2a92f7b2df847fd9f7e98a41698d5f9dd71",
    "85fa25592999b4c6b81cafedeb65b58b66bfacfb56c096f2198beb9a2b906022",
    "2e2b13d9ea4684cb36856b9ec14611afc21f00de0b1f76487fd1adddefaafedb",
)


def graph6(n, edges):
    bits = [int((i, j) in edges) for j in range(n) for i in range(j)]
    bits.extend([0] * (-len(bits) % 6))
    return chr(63 + n) + "".join(chr(63 + sum(bit << (5-k) for k, bit in enumerate(bits[i:i+6])))
                                  for i in range(0, len(bits), 6))


def all_encodings(faces):
    rings = [ring for ring, _ in faces]
    pentagons = tuple(i for i, (_, w) in enumerate(faces) if w == [5] * 5)
    rectangles = tuple(i for i, (_, w) in enumerate(faces) if w == [4] * 4)
    vertices = sorted({v for ring in rings for v in ring})
    edges = [{tuple(sorted((v, ring[j - 1]))) for j, v in enumerate(ring)} for ring in rings]
    original = set.union(*edges)
    bare = set()
    covers = assignments = 0
    for k in range(min(len(rectangles), 12 - len(pentagons)) + 1):
        for chosen in combinations(rectangles, k):
            selected = pentagons + chosen
            membership = defaultdict(list)
            for site, face in enumerate(selected):
                for v in rings[face]:
                    membership[v].append(site)
            singletons = [v for v in vertices if v not in membership]
            size = len(selected) + len(singletons)
            if size > 12:
                continue
            covers += 1
            for site, v in enumerate(singletons, len(selected)):
                membership[v].append(site)
            surviving = original - set().union(*(edges[i] for i in selected))
            shared = [v for v in vertices if len(membership[v]) > 1]
            owner = {v: sites[0] for v, sites in membership.items()}
            for choice in product(*(membership[v] for v in shared)):
                owner.update(zip(shared, choice))
                core_edges = {tuple(sorted((owner[u], owner[v]))) for u, v in surviving}
                for v in shared:
                    core_edges.update(tuple(sorted((owner[v], other)))
                                      for other in membership[v] if other != owner[v])
                assert all(u < v for u, v in core_edges)
                bare.add(graph6(size, core_edges))
                assignments += 1
    assert bare
    return {"pentagons": len(pentagons), "rectangles": len(rectangles),
            "site_covers": covers, "corner_assignments": assignments, "bare_graph6": sorted(bare)}


def main():
    with ZipFile(ARCHIVE) as archive, TemporaryDirectory() as folder:
        directory = Path(folder)
        with gzip.GzipFile(fileobj=archive.open("ports/pentagons.jsonl.gz")) as stream:
            rows = {r["id"]: r["faces"] for r in map(json.loads, stream) if r["id"] in MAP_IDS}
        assert len(rows) == len(MAP_IDS)
        witnesses = {key: all_encodings(rows[key]) for key in MAP_IDS}
        cores = sorted({g for row in witnesses.values() for g in row["bare_graph6"]})
        (directory / "bare.g6").write_text("\n".join(cores) + "\n")
        for name in ("cover_tri.cpp", "triangulations-can.g6"):
            (directory / name).write_bytes(archive.read("ports/" + name))
        subprocess.run(["c++", "-std=c++17", "-O3", "cover_tri.cpp", "-o", "match"], cwd=directory, check=True)
        hits = subprocess.run(["./match", "bare.g6", "triangulations-can.g6"], cwd=directory,
                              capture_output=True, text=True, check=True)
        hosts = defaultdict(set)
        lines = hits.stdout.splitlines()
        assert len(lines) == 7595
        for line in lines:
            host, *indices = line.split()
            for i in indices:
                hosts[cores[int(i)]].add(host)
    used = set()
    for key, row in witnesses.items():
        possible = set.union(*(hosts[g] for g in row["bare_graph6"]))
        assert possible and possible.isdisjoint(used)
        used.update(possible)
        row["eligible_hosts"] = sorted(possible)
        print(key[:10], row["site_covers"], row["corner_assignments"], len(row["bare_graph6"]), len(possible))
    OUTPUT.parent.mkdir(exist_ok=True)
    OUTPUT.write_text(json.dumps({"packing_size": len(witnesses), "maps": witnesses}, indent=2) + "\n")


if __name__ == "__main__":
    main()
