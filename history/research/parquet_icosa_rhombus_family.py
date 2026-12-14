"""Classify every face-disjoint triangle merger in the snub dodecahedron.

Usage: python3.10 research/parquet_icosa_rhombus_family.py
Use --matching MASK to export an angular map and host certificate. The bit
order is lexicographic on the 90 eligible edges in the physical map. The
--mask option instead uses the 30 independent seams indexed by host edges.

Each mask yields a polyhedral sphere and an all-unit intrinsic metric. The
pentagon sites cover every vertex and have precisely the icosahedral contacts.
Splitting the rhombi between the two 120-degree corners recovers the unit
snub dodecahedron as an intrinsic surface, for every mask.

If a marked sphere has a strictly convex realization with genuine facets,
every positive assignment of lengths closing the marked planar faces has
one. Keep each old spatial edge direction, scale to the new lengths, and
integrate the edge vectors. Integration is path-independent because the
face cycles close and the sphere has zero first homology. For any original
outward facet normal, each vertex off that facet has a strictly ascending
edge path to it (a vertex locally maximizing a linear function on a convex
polytope maximizes it globally). Heights along the same paths still increase.
This gives strict support at all nonincident vertices. The positive closed
face cycles retain their ordered edge directions and are strictly convex.

Consequently existence for any lengths implies existence for the all-unit
metric. Alexandrov uniqueness of convex realization of that intrinsic metric
then forces the snub dodecahedron, with its 92 genuine facets. A nonempty
mask would have fewer. Thus only the empty mask represents a PP.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations
import json

import networkx as nx

from parquet_decode_host import check_decoration, fingerprint, parse_host, project_code
from parquet_rigid_host_lifts import boundary


SNUB_ID = "67fbbe2f876c62c3c9ee6c9f2e7a40bec76317043ddb5085944c9979c134b234"


class SnubFamily:
    """Construct the snub combinatorially on the 60 darts of the icosahedron."""

    def __init__(self):
        self.host = parse_host("icosahedron")
        _, embedding = nx.check_planarity(self.host)
        self.darts = sorted(embedding.edges())
        vertex = {dart: i for i, dart in enumerate(self.darts)}
        self.edges = sorted(tuple(sorted(e)) for e in self.host.edges())
        self.blocks = [None] * len(vertex)
        self.owners = [u for u, v in self.darts]
        self.base = []
        for u in self.host:
            rim = [vertex[u, v] for v in embedding.neighbors_cw_order(u)]
            self.base.append((rim, [108] * 5))
            for j, v in enumerate(rim):
                self.blocks[v] = [(u, j)]

        third = {}
        seen = set()
        for u, v in self.darts:
            if (u, v) in seen:
                continue
            a, b, c = embedding.traverse_face(u, v, seen)
            self.base.append(([vertex[a, b], vertex[b, c], vertex[c, a]], [60] * 3))
            third.update({(a, b): c, (b, c): a, (c, a): b})

        # Two oriented triangular chambers share each underlying host edge.
        self.panels = [
            (vertex[u, v], vertex[v, third[u, v]], vertex[v, u], vertex[u, third[v, u]])
            for u, v in self.edges
        ]

    def facets(self, mask):
        if not 0 <= mask < 1 << len(self.panels):
            raise ValueError("mask must lie between 0 and 2^30 - 1")
        result = self.base.copy()
        for i, (a, b, c, d) in enumerate(self.panels):
            if mask & (1 << i):
                result.append(([a, b, c, d], [120, 60, 120, 60]))
            else:
                result.extend([([a, b, c], [60] * 3), ([c, d, a], [60] * 3)])
        return result

    def witness(self, mask):
        record = dict(site_types="P" * 12, blocks=self.blocks, owners=self.owners,
                      facets=self.facets(mask))
        check_decoration(self.host, record)
        return record

    def audit(self):
        full = (1 << len(self.panels)) - 1
        snub, merged = (self.witness(mask)["facets"] for mask in (0, full))
        assert fingerprint(project_code(snub)) == SNUB_ID
        assert Counter(len(f) for f, _ in snub) == {3: 80, 5: 12}
        assert Counter(len(f) for f, _ in merged) == {3: 20, 4: 30, 5: 12}
        check = nx.Graph([e for ring, _ in merged for e in boundary(ring)])
        assert nx.node_connectivity(check) >= 3
        diagonal = {tuple(sorted((a, c))) for a, _, c, _ in self.panels}
        assert len(diagonal) == 30 and len({v for edge in diagonal for v in edge}) == 60
        primal = nx.Graph([e for ring, _ in snub for e in boundary(ring)])
        between = defaultdict(list)
        for u, v in primal.edges():
            s, t = self.owners[u], self.owners[v]
            if s != t:
                between[tuple(sorted((s, t)))].append((u, v))
        assert set(between) == set(self.edges)
        for (s, t), edges in between.items():
            path = nx.Graph(edges)
            assert sorted(dict(path.degree()).values()) == [1, 1, 2, 2] and nx.is_connected(path)
            a, c = sorted(v for v, d in path.degree() if d == 2)
            assert (a, c) in diagonal
            assert {self.darts[a], self.darts[c]} == {(s, t), (t, s)}
        return primal


def automorphisms(family, primal):
    # The recovered middle edges and pentagons determine both ends of every
    # dart label. Thus any automorphism lifts uniquely from its host action.
    vertex = {dart: i for i, dart in enumerate(family.darts)}
    host_group = nx.isomorphism.GraphMatcher(family.host, family.host)
    for g in host_group.isomorphisms_iter():
        lift = [vertex[g[u], g[v]] for u, v in family.darts]
        if all(primal.has_edge(lift[i], lift[j]) for i, j in primal.edges()):
            yield g, lift


def cycles(perm):
    unused = set(range(len(perm)))
    while unused:
        i = min(unused)
        orbit = []
        while i in unused:
            unused.remove(i)
            orbit.append(i)
            i = perm[i]
        yield orbit


def subset_orbits(family, group):
    """Every marked isomorphism extends to the unmerged snub by splitting rhombi."""
    index = {edge: i for i, edge in enumerate(family.edges)}
    inventory = Counter()
    for g, _ in group:
        perm = [index[tuple(sorted((g[u], g[v])))] for u, v in family.edges]
        inventory[tuple(sorted(map(len, cycles(perm))))] += 1
    counts = [0] * 31
    for sizes, multiplicity in inventory.items():
        fixed = [1] + [0] * 30
        for length in sizes:
            for k in range(30, length - 1, -1):
                fixed[k] += fixed[k-length]
        counts = [a + multiplicity*b for a, b in zip(counts, fixed)]
    assert all(count % len(group) == 0 for count in counts)
    return inventory, [n // len(group) for n in counts]


def all_mergers(facets):
    """Check that every matching in the triangle dual leaves a polyhedral map.

    Each removed diagonal merges two disks to an embedded quadrilateral disk,
    and both edges of each two-step detour survive. Remaining facial cells
    therefore form a regular sphere decomposition. The pairwise intersection
    tests and minimum degree establish the polyhedral embedding criterion
    (facial polygons intersect properly), equivalent here to 3-connectivity.
    """
    rings = [ring for ring, _ in facets]
    incident = defaultdict(list)
    for i, ring in enumerate(rings):
        for e in boundary(ring):
            incident[e].append(i)
    panels = []
    for (a, c), faces in sorted(incident.items()):
        i, j = faces
        if len(rings[i]) == len(rings[j]) == 3:
            b, = set(rings[i]) - {a, c}
            d, = set(rings[j]) - {a, c}
            panels.append(((a, c), (a, b, c, d), frozenset(faces)))
    def proper(r, s):
        common = set(r).intersection(s)
        return len(common) <= 1 or (len(common) == 2 and len(boundary(r) & boundary(s)) == 1)
    for _, r, faces in panels:
        assert all(proper(r, s) for i, s in enumerate(rings) if i not in faces)
    for (_, r, faces), (_, s, others) in combinations(panels, 2):
        if faces.isdisjoint(others):
            assert proper(r, s)
    # Each vertex has four cyclically consecutive triangles and a pentagon.
    # A triangle matching removes at most two incident edges, leaving degree >= 3.
    assert all(sum(v in r for r in rings if len(r) == 3) == 4 for v in range(60))
    return panels


def merge_selected(family, panels, mask):
    if not 0 <= mask < 1 << len(panels):
        raise ValueError("mask out of range")
    consumed = set()
    merged = []
    for i, (_, ring, pair) in enumerate(panels):
        if mask & (1 << i):
            if not consumed.isdisjoint(pair):
                raise ValueError("a triangle cannot participate in two mergers")
            consumed.update(pair)
            merged.append((ring, [120, 60, 120, 60]))
    kept = [f for i, f in enumerate(family.facets(0)) if i not in consumed]
    result = dict(site_types="P" * 12, blocks=family.blocks, owners=family.owners,
                  facets=kept + merged)
    check_decoration(family.host, result)
    return result


def fixed_matchings(panels, lift):
    """A fixed matching selects whole seam orbits, sharing no triangle."""
    index = {e: i for i, (e, _, _) in enumerate(panels)}
    perm = [index[tuple(sorted((lift[a], lift[b])))] for (a, b), _, _ in panels]
    options = []
    for orbit in cycles(perm):
        joined = frozenset(t for k in orbit for t in panels[k][2])
        if len(joined) == 2*len(orbit):
            options.append((joined, len(orbit)))

    # Eliminate used triangle bits once no remaining seam touches them.
    # Each coefficient occupies 91 bits because there are at most 2^90 subsets.
    remaining = Counter(t for faces, count in options for t in faces)
    active = set()
    dp = {0: 1}
    while options:
        def cost(option):
            faces, _ = option
            new = len(faces - active)
            return (new - sum(remaining[t] == 1 for t in faces), new, min(faces))
        option = min(options, key=cost)
        options.remove(option)
        faces, size = option
        active.update(faces)
        for t in faces:
            remaining[t] -= 1
        ended = {t for t in faces if remaining[t] == 0}
        active.difference_update(ended)
        retain = ~sum(1 << t for t in ended)
        used = sum(1 << t for t in faces)
        after = defaultdict(int)
        for mask, poly in dp.items():
            after[mask & retain] += poly
            if not mask & used:
                after[(mask | used) & retain] += poly << (91 * size)
        dp = after
    assert set(dp) == {0}
    return [(dp[0] >> (91*k)) & ((1 << 91)-1) for k in range(41)]


def check_labelled_matchings(panels):
    """Count labelled matchings independently by deleting a triangle or its pair."""
    adjacency = defaultdict(int)
    for _, _, pair in panels:
        u, v = pair
        adjacency[u] |= 1 << v
        adjacency[v] |= 1 << u

    @lru_cache(None)
    def count(mask):
        if not mask:
            return 1
        candidates = mask
        minimum_degree = len(adjacency) + 1
        while candidates:
            bit = candidates & -candidates
            vertex = bit.bit_length() - 1
            neighbors = adjacency[vertex] & mask
            if neighbors.bit_count() < minimum_degree:
                minimum_degree = neighbors.bit_count()
                selected, joined = bit, neighbors
            candidates ^= bit
        unselected = mask ^ selected
        total = count(unselected)
        while joined:
            bit = joined & -joined
            total += count(unselected ^ bit)
            joined ^= bit
        return total

    return count(sum(1 << i for i in adjacency))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--mask", type=lambda n: int(n, 0), help="export mask on 30 independent seams")
    mode.add_argument("--matching", type=lambda n: int(n, 0),
                      help="export an arbitrary matching mask on 90 lexicographically ordered physical seams")
    args = parser.parse_args()
    family = SnubFamily()
    primal = family.audit()
    if args.mask is not None:
        print(json.dumps(family.witness(args.mask), separators=(",", ":")))
        return
    panels = all_mergers(family.facets(0))
    if args.matching is not None:
        print(json.dumps(merge_selected(family, panels, args.matching), separators=(",", ":")))
        return
    assert len(panels) == 90
    group = list(automorphisms(family, primal))
    inventory, counts = subset_orbits(family, group)
    all_fixed = [fixed_matchings(panels, lift) for _, lift in group]
    labelled = check_labelled_matchings(panels)
    assert labelled == max(sum(f) for f in all_fixed)  # identity fixes every matching
    totals = [sum(values) for values in zip(*all_fixed)]
    assert all(v % len(group) == 0 for v in totals)
    by_size = [v // len(group) for v in totals]
    print(json.dumps({
        "host_graph6": nx.to_graph6_bytes(family.host, header=False).strip().decode(),
        "vertices": 60, "sites": "P" * 12, "snub_map_id": SNUB_ID,
        "physical_map_automorphisms": sum(inventory.values()),
        "subfamily_30_independent_seams": {
            "seam_cycle_types": [
                {"cycles_by_length": dict(Counter(c)), "multiplicity": number}
                for c, number in sorted(inventory.items())
            ],
            "labelled_masks": 2**30, "angular_types_by_number_erased": counts,
            "angular_types": sum(counts), "realized": counts[0], "excluded": sum(counts[1:]),
        },
        "triangular_triangular_seams": len(panels),
        "labelled_matchings": labelled,
        "fixed_matching_counts_and_group_multiplicities": dict(sorted(Counter(map(sum, all_fixed)).items())),
        "angular_types_by_number_erased": by_size,
        "angular_types": sum(by_size), "realized": by_size[0], "excluded": sum(by_size[1:]),
        "geometric_argument": "positive-length transfer and Alexandrov uniqueness",
    }, indent=2))


if __name__ == "__main__":
    main()
