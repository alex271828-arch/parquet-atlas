"""Search a smaller cover of the archive by varying the order of the selected faces."""
import argparse
from collections import defaultdict
from functools import lru_cache
from gzip import GzipFile
import json
from pathlib import Path
from random import Random
import runpy
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"
DIRECTORY = ROOT / "output/parquet-core-seed-search"


def priority(count, trial):
    order = list(range(count))
    if trial == 1:
        order.reverse()
    elif trial > 1:
        Random(trial).shuffle(order)
    return order


def variations(faces, selected, trials):
    memberships = defaultdict(list)
    perimeter = set()
    edges = set()
    for i, (ring, _) in enumerate(faces):
        boundary = {tuple(sorted((ring[j - 1], v))) for j, v in enumerate(ring)}
        edges.update(boundary)
        if i in selected:
            site = selected.index(i)
            perimeter.update(boundary)
            for v in ring:
                memberships[v].append(site)
    vertices = sorted({v for edge in edges for v in edge})
    owners = [None] * (max(vertices) + 1)
    n = len(selected)
    shared = []
    for v in vertices:
        sites = memberships[v]
        if not sites:
            owners[v] = n
            n += 1
        elif len(sites) == 1:
            owners[v] = sites[0]
        else:
            shared.append((v, sites))
    width = (n * (n - 1) // 2 + 5) // 6
    bits = [[0] * n for _ in range(n)]
    for j in range(n):
        for i in range(j):
            bits[i][j] = bits[j][i] = 1 << (6 * width - 1 - j * (j - 1) // 2 - i)
    surviving = edges - perimeter
    output = {}
    for trial in range(trials if shared else 1):
        rank = priority(len(selected), trial)
        position = {site: i for i, site in enumerate(rank)}
        mask = 0
        for v, sites in shared:
            owners[v] = owner = min(sites, key=position.__getitem__)
            for site in sites:
                mask |= bits[owner][site]
        for a, b in surviving:
            mask |= bits[owners[a]][owners[b]]
        key = chr(n + 63) + "".join(chr(63 + (mask >> k & 63)) for k in range(6 * (width - 1), -1, -6))
        output.setdefault(key, trial)
    return output


def canonicalize(graphs):
    rows = sorted(set(graphs))
    result = subprocess.run(["labelg", "-q"], input="\n".join(rows) + "\n", text=True,
                            capture_output=True, check=True)
    return dict(zip(rows, result.stdout.splitlines(), strict=True))


def smallest_library(hosts, masks):
    # A choice must intersect each option set. Enforcing the inclusion-minimal
    # sets suffices for the finite pool of trial encodings.
    constraints = []
    for m in sorted(set(masks), key=int.bit_count):
        if not any((c & m) == c for c in constraints):
            constraints.append(m)
    def bits(mask):
        while mask:
            bit = mask & -mask
            yield bit.bit_length() - 1
            mask ^= bit

    signatures = [0] * len(hosts)
    for i, constraint in enumerate(constraints):
        for j in bits(constraint):
            signatures[j] |= 1 << i
    representative = {s: j for j, s in enumerate(signatures) if s}
    maximal = []
    for s in sorted(representative, key=int.bit_count, reverse=True):
        if not any((s & t) == s for t in maximal):
            maximal.append(s)
    options = [[s for s in maximal if s & (1 << i)] for i in range(len(constraints))]

    @lru_cache(None)
    def solve(active):
        if not active:
            return ()
        i = min(bits(active), key=lambda j: len(options[j]))
        return min(((representative[s],) + solve(active & ~s) for s in options[i]), key=len)

    solution = solve((1 << len(constraints)) - 1)
    print("Irredundant map constraints", len(constraints), "host patterns", len(maximal),
          "exact subproblems", solve.cache_info().currsize, flush=True)
    return sum(1 << j for j in solution)


def main(trials, original_hosts_only, include_pentagon_free):
    assert trials > 0
    with ZipFile(ARCHIVE) as archive, TemporaryDirectory() as folder:
        work = Path(folder)
        for name in ("cover_tri.cpp", "check_cores.py", "check_cover.py"):
            (work / name).write_bytes(archive.read("ports/" + name))
        reference = runpy.run_path(str(work / "check_cores.py"))
        verifier = runpy.run_path(str(work / "check_cover.py"))
        domain = "all" if include_pentagon_free else "pentagon"
        original = json.loads(archive.read("ports/triangulation-cover.json"))[domain]["selected_triangle_templates"]
        hosts = original if original_hosts_only else archive.read("ports/triangulations-can.g6").decode().splitlines()
        source_files = [("pentagons.jsonl.gz", "results.json.gz")]
        if include_pentagon_free:
            source_files.append(("pfree.jsonl.gz", "pfree-core.json.gz"))
        archive_codes = {}
        targets = {}
        variants = {}
        for maps, records in source_files:
            archive_codes.update({r[0]: r[-1] for r in json.load(GzipFile(fileobj=archive.open("ports/" + records)))["records"]})
            for line in GzipFile(fileobj=archive.open("ports/" + maps)):
                row = json.loads(line)
                faces = row["faces"]
                selected, _ = reference["pick"](faces)
                targets[row["id"]] = (faces, selected)
                variants[row["id"]] = variations(faces, selected, trials)
        canonical = canonicalize(g for options in variants.values() for g in options)
        options = {}
        for key, graphs in variants.items():
            assert canonical[next(g for g, t in graphs.items() if t == 0)] == archive_codes[key]
            d = {}
            for g, t in graphs.items():
                d.setdefault(canonical[g], t)
            options[key] = d
        cores = sorted(set(canonical.values()))
        print("Distinct candidate bare graphs", len(cores), flush=True)
        (work / "targets.g6").write_text("\n".join(cores) + "\n")
        (work / "hosts.g6").write_text("\n".join(hosts) + "\n")
        subprocess.run(["c++", "-std=c++17", "-O3", "cover_tri.cpp", "-o", "cover"], cwd=work, check=True)
        result = subprocess.run(["./cover", "targets.g6", "hosts.g6"], cwd=work, text=True,
                                capture_output=True, check=True)
        eligible = defaultdict(int)
        for j, line in enumerate(result.stdout.splitlines()):
            name, *hits = line.split()
            assert name == hosts[j]
            for i in hits:
                eligible[cores[int(i)]] |= 1 << j
        masks = []
        for d in options.values():
            mask = 0
            for g in d:
                mask |= eligible[g]
            assert mask
            masks.append(mask)
        library = smallest_library(hosts, masks)
        witnesses = {}
        seen = {}
        verify_graphs = []
        for key, d in options.items():
            t, g = min((t, g) for g, t in d.items() if eligible[g] & library)
            faces, selected = targets[key]
            order = priority(len(selected), t)
            chosen = [selected[i] for i in order]
            n, edges, _ = reference["encode"](faces, chosen)
            verify_graphs.append(reference["graph6"](n, edges))
            host_bit = eligible[g] & library
            host = hosts[(host_bit & -host_bit).bit_length() - 1]
            if g not in seen:
                mp = verifier["find_embedding"](verifier["graph"](g), verifier["graph"](host))
                verifier["verifies"](g, host, mp)
                seen[g] = {"host": host, "injection": mp}
            witnesses[key] = [t, g]
        checked = canonicalize(verify_graphs)
        assert [checked[g] for g in verify_graphs] == [g for _, g in witnesses.values()]
        selected_hosts = [h for j, h in enumerate(hosts) if library & (1 << j)]
        assert set(selected_hosts) == {s["host"] for s in seen.values()}
        triangulated = sorted(set(cores) & set(archive.read("ports/triangulations-can.g6").decode().splitlines()))
        original_mask = sum(1 << j for j, h in enumerate(hosts) if h in original)
        summary = {"trial_face_orders": trials, "maps": len(targets), "candidate_graphs": len(cores),
                   "host_pool": len(hosts), "triangulations_as_bare_graphs": len(triangulated),
                   "triangulated_cores_outside_original_library": len(set(triangulated) - set(original)),
                   "candidate_graphs_outside_original_library": sum(not eligible[g] & original_mask for g in cores),
                   "certified_host_count": len(selected_hosts), "used_bare_graphs": len(seen),
                   "changed_ownership_maps": sum(t > 0 for t, _ in witnesses.values())}
        print(json.dumps(summary))
        DIRECTORY.mkdir(exist_ok=True)
        name = "ownership-cover" + ("-all" if include_pentagon_free else "") + ("-original-hosts" if original_hosts_only else "") + ".json"
        (DIRECTORY / name).write_text(json.dumps({"summary": summary, "host_graph6": selected_hosts,
                                     "triangulated_candidate_cores": triangulated,
                                     "embeddings": seen, "map_to_trial_and_core": witnesses}, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trials", type=int, default=32)
    parser.add_argument("--original-hosts-only", action="store_true")
    parser.add_argument("--include-pentagon-free", action="store_true")
    args = parser.parse_args()
    main(args.trials, args.original_hosts_only, args.include_pentagon_free)
