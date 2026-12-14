"""Enumerate finite angular lifts of a specified unavoidable triangulated core.

A decoded lift lists the oriented cyclic facets and, at each original vertex,
its incident sites.  Outputs are combinatorial candidates.  Realizability can
be imposed separately.  For a universal upper library retaining the angular
candidates is enough.  Use --library for the complete residual search.
"""

import argparse
from itertools import combinations, product
import json
from pathlib import Path
from zipfile import ZipFile

import networkx as nx


ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "output/parquet-universal-hosts"
SEEDS = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"


def ordered_pair(i, j):
    return (i, j) if i < j else (j, i)


def all_hosts():
    with ZipFile(SEEDS) as source:
        return source.read("ports/triangulations-can.g6").decode().splitlines()


def site_types(graph):
    # A singleton has at most five incident surviving original edges.
    mandatory = {v for v in graph if graph.degree(v) > 5}
    optional = sorted(set(graph) - mandatory)
    for n in range(len(optional) + 1):
        for extra in combinations(optional, n):
            polygons = sorted(mandatory.union(extra))
            for labels in product("PR", repeat=len(polygons)):
                kinds = ["V"] * len(graph)
                for site, kind in zip(polygons, labels):
                    kinds[site] = kind
                yield tuple(kinds)


def partitions(graph, kinds):
    """Blocks identify polygon slots at the same original corner."""
    arity = {"P": 5, "R": 4, "V": 1}
    slots = tuple((site, j) for site, kind in enumerate(kinds) for j in range(arity[kind]))
    groups = []

    def extend(remaining):
        if not remaining:
            yield tuple(groups)
            return
        first, *others = remaining
        site = first[0]
        candidates = [slot for slot in others if kinds[site] != "V" and
                      kinds[slot[0]] != "V" and graph.has_edge(site, slot[0])]
        choices = [(first,)]
        choices.extend((first, a) for a in candidates)
        choices.extend((first, a, b) for a, b in combinations(candidates, 2)
                       if graph.has_edge(a[0], b[0]))
        for block in choices:
            groups.append(block)
            yield from extend(tuple(x for x in others if x not in block))
            groups.pop()

    yield from extend(slots)


def rings_for(blocks, kinds):
    vid = {slot: i for i, block in enumerate(blocks) for slot in block}
    rings = {site: tuple(vid[site, j] for j in range(5 if kind == "P" else 4))
             for site, kind in enumerate(kinds) if kind != "V"}
    return rings


def boundary(ring):
    return {ordered_pair(ring[i-1], v) for i, v in enumerate(ring)}


def extra_edge_sets(graph, groups, rings, kinds):
    """Impose every required forced pair and degrees before the sphere test."""
    rim = set().union(*(boundary(r) for r in rings.values()))
    for a, b in combinations(rings.values(), 2):
        common = set(a) & set(b)
        if len(common) > 2 or (len(common) == 2 and tuple(sorted(common)) not in boundary(a) & boundary(b)):
            return
    n = len(groups)
    caps = []
    for group in groups:
        assigned = [108 if kinds[i] == "P" else 90 for i in group if kinds[i] != "V"]
        caps.append(min(5, len(assigned) + (359 - sum(assigned)) // 60))
    degree = [0] * n
    for v, w in rim:
        degree[v] += 1
        degree[w] += 1
    if any(d > cap for d, cap in zip(degree, caps)):
        return
    required = {ordered_pair(v, w) for v, w in graph.edges} - {
        tuple(sorted(block)) for block in groups if len(block) == 2}
    witnesses = {p: [] for p in sorted(required)}
    optional = []
    for v, w in combinations(range(n), 2):
        if (v, w) in rim:
            continue
        left, right = groups[v], groups[w]
        if any(not graph.has_edge(a, b) for a in left for b in right):
            continue
        if len(left) == len(right) == 1 and ordered_pair(left[0], right[0]) in required:
            witnesses[ordered_pair(left[0], right[0])].append((v, w))
        else:
            optional.append((v, w))
    if any(not edges for edges in witnesses.values()):
        return
    batches = sorted(witnesses.values(), key=len)
    edges = [(e, i) for i, batch in enumerate(batches) for e in batch]
    edges.extend((e, -1) for e in optional)
    last = {i: j for j, (_, i) in enumerate(edges) if i >= 0}
    taken = [0] * len(batches)
    chosen = set(rim)
    unused = [0] * n
    for (v, w), _ in edges:
        unused[v] += 1
        unused[w] += 1
    if any(degree[i] + unused[i] < 3 for i in range(n)):
        return

    def visit(j):
        if j == len(edges):
            yield tuple(sorted(chosen))
            return
        (v, w), i = edges[j]
        unused[v] -= 1
        unused[w] -= 1
        if degree[v] < caps[v] and degree[w] < caps[w]:
            degree[v] += 1
            degree[w] += 1
            if i >= 0:
                taken[i] += 1
            chosen.add((v, w))
            yield from visit(j + 1)
            chosen.remove((v, w))
            if i >= 0:
                taken[i] -= 1
            degree[v] -= 1
            degree[w] -= 1
        if degree[v] + unused[v] >= 3 and degree[w] + unused[w] >= 3:
            if i < 0 or last[i] != j or taken[i]:
                yield from visit(j + 1)
        unused[v] += 1
        unused[w] += 1

    yield from visit(0)


def angular_lifts(graph, kinds, blocks):
    rings = rings_for(blocks, kinds)
    groups = [tuple(i for i, _ in block) for block in blocks]
    selected = {frozenset(r): (kinds[i], boundary(r)) for i, r in rings.items()}
    if len(selected) != len(rings):
        return
    for edges in extra_edge_sets(graph, groups, rings, kinds):
        primal = nx.Graph()
        primal.add_nodes_from(range(len(blocks)))
        primal.add_edges_from(edges)
        planar, embed = nx.check_planarity(primal)
        if not planar or nx.node_connectivity(primal) < 3:
            continue
        seen = set()
        cycles = [embed.traverse_face(v, w, seen) for v in embed for w in embed[v] if (v, w) not in seen]
        menus, found = [], set()
        for cycle in cycles:
            face = frozenset(cycle)
            if face in selected and boundary(cycle) == selected[face][1]:
                kind = selected[face][0]
                menus.append([(108 if kind == "P" else 90,) * len(cycle)])
                found.add(face)
            elif len(cycle) == 3:
                menus.append([(60, 60, 60)])
            elif len(cycle) == 4:
                menus.append([(90,) * 4] + [tuple(120 if i in obtuse else 60 for i in range(4))
                                            for obtuse in combinations(range(4), 2)])
            else:
                break
        else:
            if found != set(selected):
                continue
            totals = [0] * len(blocks)
            labels = []

            def choose(i):
                if i == len(cycles):
                    yield dict(site_types="".join(kinds), blocks=blocks,
                               facets=[(cycle, label) for cycle, label in zip(cycles, labels)])
                    return
                for label in menus[i]:
                    if any(totals[v] + a >= 360 for v, a in zip(cycles[i], label)):
                        continue
                    for v, a in zip(cycles[i], label):
                        totals[v] += a
                    labels.append(label)
                    yield from choose(i + 1)
                    labels.pop()
                    for v, a in zip(cycles[i], label):
                        totals[v] -= a

            yield from choose(0)


def lifts(code, fixed=None):
    graph = nx.from_graph6_bytes(code.encode())
    for kinds in ([fixed] if fixed is not None else site_types(graph)):
        if any(kind == "V" and graph.degree(v) > 5 for v, kind in enumerate(kinds)):
            continue
        for blocks in partitions(graph, kinds):
            yield from angular_lifts(graph, kinds, blocks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--host", help="graph6 string of a twelve-vertex triangulation")
    group.add_argument("--library", action="store_true", help="emit universal library, with slow residual tests")
    group.add_argument("--singletons", action="store_true", help="run complete singleton-only sector")
    group.add_argument("--catalog", action="store_true", help="write the residual and degree-bounded lists")
    parser.add_argument("--types", help="fixed 12-character string over P,R,V for one host")
    parser.add_argument("--use-degree-bound", action="store_true",
                        help="with --library, use the certified degree bound on residual hosts")
    args = parser.parse_args()
    hosts = all_hosts()
    if args.host:
        if args.host not in hosts or (args.types and (len(args.types) != 12 or set(args.types) - set("PRV"))):
            parser.error("use a catalogued host and twelve permitted site types")
        for lift in lifts(args.host, args.types):
            print(json.dumps(lift), flush=True)
        return
    if args.singletons:
        for host in hosts:
            lift = next(lifts(host, "V" * 12), None)
            if lift is not None:
                print(json.dumps(dict(host=host, lift=lift)), flush=True)
        return
    fixed = set((DIRECTORY / "proper-twelve-hosts.g6").read_text().splitlines())
    if args.catalog:
        residual = sorted(set(hosts) - fixed)
        degree_eleven = {h for h in residual if max(dict(nx.from_graph6_bytes(h.encode()).degree).values()) == 11}
        assert (len(fixed), len(residual), len(degree_eleven)) == (6489, 1106, 27)
        for name, collection in (("residual-full", residual), ("residual-degree-eleven", degree_eleven),
                                 ("residual-degree-at-most-ten", set(residual) - degree_eleven),
                                 ("without-private-long-bases", set(hosts) - degree_eleven)):
            (DIRECTORY / (name + ".g6")).write_text("\n".join(sorted(collection)) + "\n")
        return
    for host in hosts:
        if host in fixed:
            print(host, flush=True)
            continue
        if args.use_degree_bound:
            graph = nx.from_graph6_bytes(host.encode())
            if max(dict(graph.degree).values()) > 10:
                continue
        if next(lifts(host), None) is not None:
            print(host, flush=True)


if __name__ == "__main__":
    main()
