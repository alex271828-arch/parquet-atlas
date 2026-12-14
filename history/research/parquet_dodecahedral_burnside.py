"""Count decorations by modified centers and ordinary seats. Requires NetworkX."""

from collections import Counter

import networkx as nx


def cycles(items, image):
    remaining = set(items)
    while remaining:
        start = remaining.pop()
        orbit = {start}
        item = image(start)
        while item != start:
            remaining.remove(item)
            orbit.add(item)
            item = image(item)
        yield frozenset(orbit)


def fixed_counts(graph, symmetry):
    # Invariant panel sets are unions of complete cycles.
    subsets = [(frozenset(), 0)]
    for orbit in cycles(graph, symmetry.__getitem__):
        subsets += [(subset | orbit, n + 1) for subset, n in subsets]

    edges = [frozenset(e) for e in graph.edges]
    sites = []
    for subset, n in subsets:
        if any(edge <= subset for edge in edges):
            continue
        neighborhood = subset.union(*(graph[v] for v in subset))
        sites.append((len(subset), n, subset, neighborhood))

    def edge_image(edge):
        return frozenset(symmetry[v] for v in edge)

    # A free edge cycle has all its endpoints outside the seats and collapses.
    supports = [frozenset().union(*orbit) for orbit in cycles(edges, edge_image)]
    counts = Counter()
    for collapsed, _ in subsets:
        centers = [(m, n) for m, n, _, hood in sites if hood <= collapsed]
        for u, seat_cycles, seats, hood in sites:
            if not hood.isdisjoint(collapsed):
                continue
            blocked = collapsed | seats
            free_cycles = sum(support.isdisjoint(blocked) for support in supports)
            choices = 2 ** (seat_cycles + free_cycles)
            for m, center_cycles in centers:
                counts[m, u] += choices * 3 ** center_cycles
    return counts


def orbit_counts():
    graph = nx.icosahedral_graph()
    totals = Counter()
    group = nx.isomorphism.GraphMatcher(graph, graph)
    order = 0
    for symmetry in group.isomorphisms_iter():
        totals.update(fixed_counts(graph, symmetry))
        order += 1
    assert order == 120 and all(count % order == 0 for count in totals.values())
    return Counter({key: count // order for key, count in totals.items()})


if __name__ == "__main__":
    counts = orbit_counts()
    print("centers \\ seats" + "".join(f"{u:>14}" for u in range(4)))
    for m in range(4):
        print(f"{m:>15}" + "".join(f"{counts[m, u]:>14,}" for u in range(4)))
    print(f"Including the bare dodecahedron: {1 + sum(counts.values()):,}")
