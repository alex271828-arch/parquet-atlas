"""Orbits after removing one reverse pentagonal cupola over a deep panel."""
from collections import Counter
from itertools import combinations
import json

import networkx as nx

from parquet_rim10_family_orbits import _edge_fixed_counts, _face_actions, _subset_orbits
from parquet_sixty_ncap_witnesses import platonic


def removed_cupola_orbits():
    """Fix the removed center and allow any superset of its closed deep neighborhood.

    Only vertices of the antipodal face can support the marked decagonal belt.
    Any optional cupola seat would have to be antipodal and would exclude them all.
    """
    _, adjacency, faces = platonic(10)
    graph = nx.Graph(adjacency)
    dual = nx.Graph((i,j) for i,j in combinations(range(12),2) if set(faces[i]) & set(faces[j]))
    center = 0
    distance = nx.single_source_shortest_path_length(dual,center)
    deep_core = {i for i in dual if distance[i] <= 1}
    second_ring = sorted(i for i in dual if distance[i] == 2)
    antipode, = [i for i in dual if distance[i] == 3]
    symmetries = [(g,f) for g,f in _face_actions(graph,faces) if f[center] == center]
    assert len(symmetries) == 10 and len(deep_core) == 6 and len(second_ring) == 5
    assert set(graph) - set().union(*(set(faces[i]) for i in deep_core)) == set(faces[antipode])

    rows = []
    by_count = Counter()
    marked_count = Counter()
    for extra, orbit_size, stabilizer in _subset_orbits(second_ring,symmetries):
        deep = deep_core | set(extra)
        witnesses = set(graph) - set().union(*(set(faces[i]) for i in deep))
        free = graph.copy()
        for i in deep:
            corners = tuple(faces[i])
            free.remove_edges_from(zip(corners,corners[1:]+corners[:1]))
        fixed = Counter(_edge_fixed_counts(free,witnesses,stabilizer,None).values())
        types, r = divmod(sum(n*k[1] for k,n in fixed.items()),len(stabilizer))
        marked, s = divmod(sum(n*k[2] for k,n in fixed.items()),len(stabilizer))
        assert r == s == 0

        # Independent direct tally. Enumerate labelled subsets and (subset, vertex)
        # pairs, then take their least images under the full reflection group.
        edges = tuple(sorted(tuple(sorted(e)) for e in free.edges))
        perms = [(g, [edges.index(tuple(sorted((g[v],g[w])))) for v,w in edges])
                 for g,_ in stabilizer]
        orbit_reps, marked_reps = set(), set()
        indexed = 0
        for mask in range(1 << len(edges)):
            selected = [i for i in range(len(edges)) if mask >> i & 1]
            marks = [v for v in witnesses if sum(v in edges[i] for i in selected) == 2]
            if not marks:
                continue
            indexed += 1
            images = [(g, sum(1 << p[i] for i in selected)) for g,p in perms]
            orbit_reps.add(min(im for _,im in images))
            for v in marks:
                marked_reps.add(min((im,g[v]) for g,im in images))
        assert len(orbit_reps) == types and len(marked_reps) == marked
        by_count[len(deep)] += types
        marked_count[len(deep)] += marked
        rows.append({"additional_deep_faces":extra,"orbit_size":orbit_size,
                     "stabilizer_order":len(stabilizer),"forced_edges":30-len(edges),
                     "free_edges":len(edges),"potential_B_vertices":sorted(witnesses),
                     "indexed_eligible_subsets":indexed,"types":types,"marked_B_types":marked,
                     "burnside_terms":[{"edge_cycles":k,"fixed_subsets":n,"fixed_marked":m,
                                        "multiplicity":c} for (k,n,m),c in sorted(fixed.items())]})
    return {"removed_center":center,"required_deep_faces":sorted(deep_core),"antipodal_face":antipode,
            "strata":rows,"counts_by_deep_faces":[{"deep":k,"types":by_count[k],
               "marked_B_types":marked_count[k]} for k in sorted(by_count)],
            "unmarked_types":sum(by_count.values()),"marked_B_types":sum(marked_count.values())}


if __name__ == "__main__":
    print(json.dumps(removed_cupola_orbits(),indent=2))
