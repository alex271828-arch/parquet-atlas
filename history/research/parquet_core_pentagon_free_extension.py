"""Extend a supplied pentagon-case host library to all 304 witnessed pentagon-free maps."""
import argparse
from collections import Counter
from functools import lru_cache
import gzip
import json
from pathlib import Path
from random import Random
import runpy
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from parquet_seed_owner_covers import ARCHIVE, DIRECTORY, canonicalize, priority, smallest_library, variations


def selections(faces, limit):
    rectangles = [i for i, (_, w) in enumerate(faces) if w == [4] * 4]
    vertices = sorted({v for ring, _ in faces for v in ring})
    vertex_bits = {v: 1 << i for i, v in enumerate(vertices)}
    rings = [sum(vertex_bits[v] for v in faces[i][0]) for i in rectangles]
    @lru_cache(None)
    def union(mask):
        if not mask:
            return 0
        return rings[(mask & -mask).bit_length() - 1] | union(mask & (mask - 1))
    feasible = [(mask.bit_count() + len(vertices) - union(mask).bit_count(), mask)
                for mask in range(1 << len(rings)) if mask.bit_count() <= 12]
    feasible = [(n, mask) for n, mask in feasible if n <= 12]
    assert feasible
    feasible.sort()
    if len(feasible) > limit:
        first = limit // 2
        feasible = feasible[:first] + Random(9108).sample(feasible[first:], limit - first)
    return [[i for j, i in enumerate(rectangles) if mask & (1 << j)] for _, mask in feasible]


def host_matches(work, hosts, graphs):
    codes = sorted(set(graphs))
    (work / "graphs.g6").write_text("\n".join(codes) + "\n")
    (work / "hosts.g6").write_text("\n".join(hosts) + "\n")
    out = subprocess.run(["./cover_tri", "graphs.g6", "hosts.g6"], cwd=work, check=True,
                         text=True, capture_output=True).stdout.splitlines()
    result = {g: 0 for g in codes}
    for j, (expected, line) in enumerate(zip(hosts, out, strict=True)):
        actual, *hits = line.split()
        assert expected == actual
        for hit in hits:
            result[codes[int(hit)]] |= 1 << j
    return result


def verify(output, base_file):
    """Replay the published injections without the optimizer or a C++ compiler."""
    with gzip.open(output, "rt") as stream:
        document = json.load(stream)
    with gzip.open(base_file, "rt") as stream:
        baseline = json.load(stream)["host_graph6"]
    with ZipFile(ARCHIVE) as archive, TemporaryDirectory() as folder:
        work = Path(folder)
        for name in ("check_cores.py", "check_cover.py"):
            (work / name).write_bytes(archive.read("ports/" + name))
        reference = runpy.run_path(str(work / "check_cores.py"))
        checker = runpy.run_path(str(work / "check_cover.py"))
        maps = {row["id"]: row["faces"] for row in
                map(json.loads, gzip.decompress(archive.read("ports/pfree.jsonl.gz")).splitlines())}
        all_hosts = set(archive.read("ports/triangulations-can.g6").decode().splitlines())
    assert baseline == document["base_host_graph6"]
    extra = document["added_host_graph6"]
    hosts = baseline + extra
    assert hosts == document["host_graph6"] and len(hosts) == len(set(hosts)) and set(hosts) <= all_hosts
    records = document["maps"]
    assert len(maps) == len(records) == 304 and set(maps) == {r["id"] for r in records}
    totals = Counter()
    for row in records:
        faces = maps[row["id"]]
        selected = row["selected_rectangles_owner_priority"]
        assert len(selected) == len(set(selected))
        assert all(0 <= i < len(faces) and faces[i][1] == [4] * 4 for i in selected)
        n, edges, _ = reference["encode"](faces, selected)
        graph = reference["graph6"](n, edges)
        assert graph == row["bare_graph6_site_order"] and row["host"] in hosts
        checker["verifies"](graph, row["host"], row["injection"])
        totals[row["host"]] += 1
    assert totals == document["host_usage"]
    assert sum(totals[h] for h in baseline) == document["base_covered"]
    print("Verified", len(records), "pentagon-free maps on", len(hosts), "combined hosts")


def run(base_file, output, subset_limit, trials):
    with gzip.open(base_file, "rt") as stream:
        baseline = json.load(stream)["host_graph6"]
    with TemporaryDirectory() as path, ZipFile(ARCHIVE) as archive:
        work = Path(path)
        for name in ("check_cover.py", "check_cores.py", "cover_tri.cpp"):
            (work / name).write_bytes(archive.read("ports/" + name))
        reference = runpy.run_path(str(work / "check_cores.py"))
        verifier = runpy.run_path(str(work / "check_cover.py"))
        subprocess.run(["c++", "-std=c++17", "-O3", "cover_tri.cpp", "-o", "cover_tri"], cwd=work, check=True)
        catalog = archive.read("ports/triangulations-can.g6").decode().splitlines()
        targets = {row["id"]: row["faces"] for row in
                   map(json.loads, gzip.decompress(archive.read("ports/pfree.jsonl.gz")).splitlines())}
        assert len(targets) == 304 and len(set(catalog)) == 7595 and set(baseline) <= set(catalog)
        candidates = {}
        for key, faces in targets.items():
            options = {}
            for selected in selections(faces, subset_limit):
                for g, trial in variations(faces, selected, trials).items():
                    options.setdefault(g, tuple(selected[i] for i in priority(len(selected), trial)))
            candidates[key] = options
        canonical = canonicalize(g for options in candidates.values() for g in options)
        for key, options in candidates.items():
            reduced = {}
            for g, selected in options.items():
                reduced.setdefault(canonical[g], selected)
            candidates[key] = reduced
        matches = host_matches(work, baseline, set(canonical.values()))
        pending = [key for key, options in candidates.items() if not any(matches[g] for g in options)]
        print("Candidates", len(set(canonical.values())), "already covered", len(targets)-len(pending),
              "remaining", len(pending), flush=True)
        extra = []
        if pending:
            full = host_matches(work, catalog, (g for key in pending for g in candidates[key]))
            masks = []
            for key in pending:
                mask = 0
                for g in candidates[key]:
                    mask |= full[g]
                assert mask
                masks.append(mask)
            solution = smallest_library(catalog, masks)
            extra = [g for j, g in enumerate(catalog) if solution & (1 << j)]
        hosts = baseline + extra
        hits = host_matches(work, hosts, set(canonical.values()))
        witnesses = []
        for key, options in candidates.items():
            faces = targets[key]
            host_index, code, selected = min(((hits[g] & -hits[g]).bit_length() - 1, g, chosen)
                                              for g, chosen in options.items() if hits[g])
            host = hosts[host_index]
            n, edges, _ = reference["encode"](faces, list(selected))
            labelled = reference["graph6"](n, edges)
            mapping = verifier["find_embedding"](verifier["graph"](labelled), verifier["graph"](host))
            assert mapping is not None
            verifier["verifies"](labelled, host, mapping)
            witnesses.append({"id": key, "selected_rectangles_owner_priority": selected,
                              "host": host, "bare_graph6_site_order": labelled, "injection": mapping})
        report = {"base_host_graph6": baseline, "added_host_graph6": extra, "host_graph6": hosts,
                  "pentagon_free_maps": len(witnesses), "base_covered": len(targets) - len(pending),
                  "subset_limit": subset_limit, "owner_trials": trials,
                  "host_usage": Counter(w["host"] for w in witnesses), "maps": witnesses}
        with gzip.open(output, "wt") as stream:
            json.dump(report, stream, separators=(",", ":"))
        print("Additional hosts", len(extra), extra, "combined hosts", len(hosts))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=DIRECTORY / "site-cover-pentagons.json.gz")
    parser.add_argument("--output", type=Path, default=DIRECTORY / "site-cover-pentagon-free.json.gz")
    parser.add_argument("--subset-limit", type=int, default=96)
    parser.add_argument("--owner-trials", type=int, default=4)
    parser.add_argument("--verify", action="store_true", help="only replay the saved certificate")
    args = parser.parse_args()
    if not args.verify:
        run(args.base, args.output, args.subset_limit, args.owner_trials)
    verify(args.output, args.base)
