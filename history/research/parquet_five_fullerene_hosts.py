"""Replay a triangulation library for the rectangle-free, trapezoid-free tight case.

The input is graph6 from Buckygen 1.1, compiled with plugin
parquet_five_dominated_fullerenes.h and invoked with -gS12 72.
requires NetworkX and nauty labelg. A fixed graph6 encodes the core before
any triangle pair is merged to a parallelogram.
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess

import networkx as nx


def graph6(pairs):
    graph = nx.Graph()
    graph.add_nodes_from(range(12))
    graph.add_edges_from(pairs)
    graph.remove_edges_from(nx.selfloop_edges(graph))
    return nx.to_graph6_bytes(graph, header=False).decode().strip()


def edges_joining(first, second):
    return (min(first, second), max(first, second))


def bare_graphs(graph):
    neighbors = {v: set(graph[v]) for v in graph}
    sites = [v for v in graph if len(neighbors[v]) == 5]
    flat = set(graph) - set(sites)
    assert len(sites) == 12 and all(len(neighbors[v]) == 6 for v in flat)
    centers = [v for v in sites if neighbors[v] <= flat]
    rim = {v: {edges_joining(a, b) for a in neighbors[v]
               for b in neighbors[v] & neighbors[a]} for v in centers}
    assert all(len(perimeter) == 5 for perimeter in rim.values())
    for count in range(len(centers) + 1):
        for selected in combinations(centers, count):
            if set().union(*(neighbors[v] for v in selected)) != flat:
                continue
            groups = {v: [sites.index(c) for c in selected if v in neighbors[c]]
                      for v in flat}
            groups.update({v: [sites.index(v)] for v in sites if v not in selected})
            removed = set().union(*(rim[c] for c in selected))
            forced = {edges_joining(*group) for group in groups.values()
                      if len(group) == 2}
            fixed = {edges_joining(s[0], q) for s in groups.values() for q in s[1:]}
            for a, b in graph.edges:
                if a in groups and b in groups and edges_joining(a, b) not in removed:
                    pair = edges_joining(groups[a][0], groups[b][0])
                    fixed.add(pair)
                    if len(groups[a]) == len(groups[b]) == 1:
                        forced.add(pair)
            forced = {pair for pair in forced if pair[0] != pair[1]}
            yield graph6(fixed), (graph6(forced) if len(forced) == 30 else None)


def canonical(graphs):
    program = subprocess.run(["labelg", "-q"], input="\n".join(graphs) + "\n",
                             capture_output=True, text=True, check=True)
    return sorted(set(program.stdout.splitlines()))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--fixed", type=Path)
    parser.add_argument("--forced", type=Path)
    args = parser.parse_args()
    unmarked = 0
    marked = 0
    fixed = set()
    forced = set()
    for line in args.input.read_bytes().splitlines():
        unmarked += 1
        graph = nx.from_graph6_bytes(line)
        for core, required in bare_graphs(graph):
            marked += 1
            fixed.add(core)
            if required:
                forced.add(required)
    fixed = canonical(sorted(fixed))
    forced = canonical(sorted(forced))
    print("unmarked, marked, fixed bare graphs, forced triangulations")
    print(unmarked, marked, len(fixed), len(forced))
    if args.fixed:
        args.fixed.write_text("\n".join(fixed) + "\n")
    if args.forced:
        args.forced.write_text("\n".join(forced) + "\n")
