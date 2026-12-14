"""Regression checks on the general host decoder's angular enumeration."""
import unittest
from itertools import combinations

import networkx as nx

from parquet_host_decorations import angular_decorations, decorate_layout, sphere_faces
from parquet_rim10_search_topology import map_code


class HostDecorationsTest(unittest.TestCase):
    def test_two_enumerations_agree_with_unused_sites_and_repeated_connections(self):
        cases = [
            (nx.complete_graph(4), "VVVV", 1),
            (nx.complete_graph(4), "RVV-", 15),
            (nx.complete_graph(4), "RR--", 5),
            (nx.octahedral_graph(), "VVVVVV", 20),
        ]
        for host, pattern, count in cases:
            with self.subTest(pattern=pattern):
                def types(strategy):
                    return {map_code(row["facets"], seed=None) for row in
                            angular_decorations(host, pattern, 6, strategy=strategy)}

                direct = types("slots")
                self.assertEqual(len(direct), count)
                self.assertEqual(direct, types("atlas"))

    def test_shared_corner_allows_nonadjacent_nonowners(self):
        # Flip an icosahedral edge. The regular dodecahedron is still encoded
        # by making the third pentagon own the triple corner on each side of
        # the removed edge. A clique test on each block would lose this lift.
        original = nx.icosahedral_graph()
        triangles = sphere_faces(original)
        edge = next(iter(original.edges))
        opposite = [next(iter(set(face)-set(edge))) for face in triangles if set(edge) <= set(face)]
        flipped = original.copy()
        flipped.remove_edge(*edge)
        flipped.add_edge(*opposite)
        triangle_number = {frozenset(f): i for i, f in enumerate(triangles)}
        _, rotation = nx.check_planarity(original)
        rings = {}
        blocks = [[] for _ in triangles]
        for site in original:
            neighbors = list(rotation.neighbors_cw_order(site))
            rings[site] = [triangle_number[frozenset((site, neighbors[j-1], v))]
                           for j, v in enumerate(neighbors)]
            for slot, vertex in enumerate(rings[site]):
                blocks[vertex].append((site, slot))

        record = next(decorate_layout(flipped, "P"*12, rings, blocks))
        self.assertEqual(sorted(map(len, (f for f, _ in record["facets"]))), [5]*12)
        noncliques = 0
        for owner, block in zip(record["owners"], record["blocks"]):
            sites = [s for s, _ in block]
            self.assertTrue(all(s == owner or flipped.has_edge(owner, s) for s in sites))
            noncliques += any(not flipped.has_edge(a, b) for a, b in combinations(sites, 2))
        self.assertEqual(noncliques, 2)

    def test_missing_third_anchor_leaves_square_antiprism_undecided(self):
        from parquet_decode_host import intrinsic_lengths
        from parquet_host_distances import resolve_distances
        bottom, top = list(range(4)), list(range(4, 8))
        facets = [(bottom, [90]*4), (top, [90]*4)]
        for i in range(4):
            j = (i+1) % 4
            facets.extend([([bottom[i], bottom[j], top[i]], [60]*3),
                           ([top[i], top[j], bottom[j]], [60]*3)])
        lengths, exclusion = intrinsic_lengths(facets)
        self.assertIsNone(exclusion)
        # A regular square antiprism exists. Up to reflection each missing
        # point still needs a third known distance to a placed anchor.
        self.assertIsNone(resolve_distances(facets, lengths))


if __name__ == "__main__":
    unittest.main()
