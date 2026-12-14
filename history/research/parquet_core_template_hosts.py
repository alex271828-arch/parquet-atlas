"""Exhaustively count minimum triangulation-host libraries for both archived core sets.

Run with Python 3.10+ and a C++17 compiler. Incidence is regenerated from the
seed paper's graph6 inputs and its exhaustive noninduced subgraph matcher.
"""
import csv
import gzip
import json
import subprocess
import tempfile
from collections import Counter
from functools import cache, reduce
from itertools import combinations_with_replacement
from operator import or_
from pathlib import Path
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"
OUTPUT = ROOT / "output/parquet-core-seed-search"


def read_inputs():
    with ZipFile(ARCHIVE) as archive:
        graphs = archive.read("ports/union.g6").decode().splitlines()
        hosts = archive.read("ports/triangulations-can.g6").decode().splitlines()
        selections = json.loads(archive.read("ports/triangulation-cover.json"))
        packings = json.loads(archive.read("ports/template-packing.json"))
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder)
            for name in ("cover_tri.cpp", "union.g6", "triangulations-can.g6"):
                (directory / name).write_bytes(archive.read("ports/" + name))
            exe = directory / "match"
            subprocess.run(["c++", "-O3", "-std=c++17", directory / "cover_tri.cpp",
                            "-o", exe], check=True)
            def match(host_file):
                result = subprocess.run([exe, directory / "union.g6", directory / host_file],
                                        check=True, capture_output=True, text=True)
                incidence = {}
                for line in result.stdout.splitlines():
                    host, *indices = line.split()
                    incidence[host] = {graphs[int(i)] for i in indices}
                return incidence

            incidence = match("triangulations-can.g6")
            bare = match("union.g6")
    assert list(incidence) == hosts and len(hosts) == len(set(hosts)) == 7595
    assert set.union(*incidence.values()) == set(graphs) and len(graphs) == 169
    assert list(bare) == graphs and all(g in bare[g] for g in graphs)
    return incidence, bare, selections, packings


def constraints(targets, incidence):
    by_graph = {g: set() for g in targets}
    for host, row in incidence.items():
        for graph in row & targets:
            by_graph[graph].add(host)
    # Covering a smaller host list automatically covers all containing lists.
    hard = {graph for graph, hosts in by_graph.items()
            if not any(other < hosts or (other == hosts and key < graph)
                       for key, other in by_graph.items())}
    return by_graph, hard


def pair_weights(single):
    pairs = Counter()
    for (m, n), (s, t) in combinations_with_replacement(single.items(), 2):
        pairs[m | s] += n * t if m != s else n * (n - 1) // 2
    return {mask: multiplicity for mask, multiplicity in pairs.items() if multiplicity}


def submask_totals(weights):
    """Count final-group choices covering each requested subset."""
    totals = Counter()
    for mask, n in weights.items():
        subset = mask
        while True:
            totals[subset] += n
            if not subset:
                break
            subset = (subset - 1) & mask
    return totals


def count_pattern(groups, packed_count, full, extra):
    """One host per packed target, with an optional specified extra-host group.

    Group packed_count consists of hosts missing all packing targets.
    If extra is a packed group, choose two distinct hosts in that group.
    Host counts are exact integers; masks index the other hard constraints.
    """
    choices = [(i, pair_weights(group) if i == extra and i < packed_count else group)
               for i, group in enumerate(groups)
               if i < packed_count or i == extra]
    choices.sort(key=lambda item: len(item[1]))
    if any(not weights for _, weights in choices):
        return 0, Counter()
    last = len(choices) - 1
    future = [0] * (len(choices) + 1)
    for i in reversed(range(len(choices))):
        future[i] = future[i + 1] | reduce(or_, choices[i][1], 0)
    final_counts = submask_totals(choices[last][1])

    @cache
    def subtotal(i, missing):
        if missing & ~future[i]:
            return 0
        if i == last:
            return final_counts.get(missing, 0)
        required = missing & ~future[i + 1]
        return sum(n * subtotal(i + 1, missing & ~m) for m, n in choices[i][1].items()
                   if m & required == required)

    total = subtotal(0, full)
    frequency = Counter()
    if total:
        prefixes = {full: 1}
        for i, (group, weights) in enumerate(choices):
            context = Counter()
            following = Counter()
            for missing, count in prefixes.items():
                for mask, number in weights.items():
                    residual = missing & ~mask
                    ways = int(not residual) if i == last else subtotal(i + 1, residual)
                    if ways:
                        context[mask] += count * ways
                        following[residual] += count * number
            if group == extra and group < packed_count:
                for mask in groups[group]:
                    frequency[group, mask] = sum(
                        (n - (mask == other)) * context[mask | other]
                        for other, n in groups[group].items())
            else:
                for mask in weights:
                    frequency[group, mask] = context[mask]
            prefixes = following
        assert prefixes == {0: total}
    subtotal.cache_clear()
    return total, frequency


def census(name, incidence, bare, selection, pack):
    targets = set(selection["coverage"])
    selected = set(selection["selected_triangle_templates"])
    packed = set(pack)
    by_graph, hard = constraints(targets, incidence)
    assert len(packed) == len(pack) and packed <= hard
    assert all(graph in incidence[host] for graph, host in selection["coverage"].items())
    assert set(selection["coverage"].values()) == selected
    remainder = sorted(hard - packed)
    full = (1 << len(remainder)) - 1
    position = {graph: i for i, graph in enumerate(pack)}
    groups = [Counter() for _ in range(len(pack) + 1)]
    classes = {}
    for host, row in incidence.items():
        in_pack = row & packed
        assert len(in_pack) <= 1
        group = position[next(iter(in_pack))] if in_pack else len(pack)
        mask = sum(1 << i for i, graph in enumerate(remainder) if graph in row)
        groups[group][mask] += 1
        classes[host] = group, mask

    total, frequencies = count_pattern(groups, len(pack), full, None)
    min_size = len(pack)
    if not total:
        min_size += 1
        for extra in range(len(groups)):
            ways, part = count_pattern(groups, len(pack), full, extra)
            total += ways
            frequencies.update(part)
    assert min_size == len(selected) and total
    usage = {host: frequencies[profile] for host, profile in classes.items()}
    assert sum(usage.values()) == min_size * total
    support = sorted(h for h, n in usage.items() if n > 0)
    forced = sorted(h for h, n in usage.items() if n == total)
    unique = sorted(set.union(*(hs for hs in by_graph.values() if len(hs) == 1)))
    assert set(forced) <= set(selected) <= set(support)
    if name == "all":
        # A short lower bound for 22 independent of the weighted counts.
        anchor, first, second = "G?z\\z{", "GIiZ~w", "GQMi~{"
        alternatives = set.union(*(by_graph[g] for g in packed - {anchor}))
        assert anchor in packed and {first, second} <= targets
        assert not (by_graph[first] | by_graph[second]) & alternatives
        assert not by_graph[anchor] & by_graph[first] & by_graph[second]
    ranges = [len(t & targets) for t in incidence.values()]
    maximal = {g: sorted(bare[g] & targets) for g in sorted(targets)
               if not any(g in bare[h] for h in targets - {g})}
    assert {g for row in maximal.values() for g in row} == targets
    record = {
        "target_count": len(targets), "triangulation_count": len(incidence),
        "maximal_bare_hosts_and_contained_targets": maximal,
        "minimum_targets_in_one_host": min(ranges), "maximum_targets_in_one_host": max(ranges),
        "irreducible_constraint_count": len(hard), "packing_targets": pack,
        "remaining_irreducible_targets": remainder,
        "minimum_cover_size": min_size, "number_of_minimum_covers": str(total),
        "hosts_in_some_minimum_cover": len(support), "hosts_in_every_minimum_cover": forced,
        "hosts_uniquely_required_by_a_single_target": unique,
        "archived_minimum_cover": sorted(selected), "minimum_cover_support": support,
    }
    print(name, min_size, total, len(support), len(forced))
    return record, usage


def main():
    incidence, bare, selections, packings = read_inputs()
    records = {}
    usage = {}
    for name in ("pentagon", "all"):
        records[name], usage[name] = census(name, incidence, bare, selections[name], packings[name])
    OUTPUT.mkdir(exist_ok=True)
    (OUTPUT / "template-hosts.json").write_text(json.dumps(records, indent=2) + "\n")
    with (OUTPUT / "minimum-18-hosts.tsv").open("w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["host_graph6", "in_archived_18", "in_every_minimum_18", "minimum_18_covers_containing_host"])
        pent = records["pentagon"]
        for host in pent["minimum_cover_support"]:
            out.writerow([host, int(host in pent["archived_minimum_cover"]),
                          int(host in pent["hosts_in_every_minimum_cover"]), usage["pentagon"][host]])
    with gzip.open(OUTPUT / "host-incidence.tsv.gz", "wt", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["host_graph6", "pentagon_target_count", "all_target_count",
                      "minimum_18_covers_containing_host", "minimum_22_covers_containing_host",
                      "contained_bare_graphs_graph6"])
        pentagon = set(selections["pentagon"]["coverage"])
        for host, row in incidence.items():
            out.writerow([host, len(row & pentagon), len(row), usage["pentagon"][host],
                          usage["all"][host], " ".join(sorted(row))])


if __name__ == "__main__":
    main()
