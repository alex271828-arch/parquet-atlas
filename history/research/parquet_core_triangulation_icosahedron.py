"""Blind enumeration of admissible parallel vertex cuts of a regular icosahedron.

Distances lie in [0,1) along unit edges. Opposite cuts on an edge have
disjoint interiors and may meet. In a triangle with two cut corners, their
cuts have to meet to avoid leaving five sides. With three cut corners
at least two pairs must meet, since initially there are six sides. Thus if
both ends of an edge are cut and leave a gap, either adjacent triangle's
third vertex must meet both cuts. Both endpoints have equal setbacks below
one half, and each opposite vertex has the complementary setback above one
half. Every contact with a large cut is a complementary small cut. Small
cuts with no large neighbor can therefore be assigned one half. Putting
all large cuts at 2/3, their cut neighbors at 1/3 and all remaining cut
vertices at 1/2 preserves precisely the contacts and gaps.

Archive identifiers are read only after the maps have been constructed and
identified by their full dart codes.
"""
import argparse
from collections import Counter
from itertools import combinations
import gzip
import json
from pathlib import Path

import networkx as nx


ROOT = Path(__file__).resolve().parents[1]
GRAPH = nx.icosahedral_graph()
VERTICES = tuple(sorted(GRAPH))
EDGES = sorted(tuple(sorted(e)) for e in GRAPH.edges)
EDGE_NUMBER = {e: i for i, e in enumerate(EDGES)}
TRIANGLES = [face for face in combinations(VERTICES, 3)
             if all(edge in EDGE_NUMBER for edge in combinations(face, 2))]
NEIGHBORS = [sum(1 << j for j in GRAPH[i]) for i in VERTICES]
_, EMBEDDING = nx.check_planarity(GRAPH)


def image_mask(mask, permutation):
    return sum(1 << j for i, j in enumerate(permutation) if mask & (1 << i))


def cut_distances(selected, high):
    distances = []
    for vertex in VERTICES:
        if not selected & (1 << vertex):
            distances.append(0)
        elif high & (1 << vertex):
            distances.append(4)
        elif high & NEIGHBORS[vertex]:
            distances.append(2)
        else:
            distances.append(3)
    return distances


def old_edge_end(vertex, neighbor, setbacks):
    if setbacks[vertex] == 0:
        return ("old", vertex)
    if setbacks[vertex] + setbacks[neighbor] == 6:
        return ("contact", *sorted((vertex, neighbor)))
    return ("cut", vertex, neighbor)


def develop(setbacks):
    faces = []
    for triangle in TRIANGLES:
        ring = []
        for u, v in zip(triangle, triangle[1:] + triangle[:1]):
            for point in (old_edge_end(u, v, setbacks), old_edge_end(v, u, setbacks)):
                if not ring or point != ring[-1]:
                    ring.append(point)
        if ring[-1] == ring[0]:
            ring.pop()
        if len(ring) not in (3, 4):
            return None
        angles = tuple(6 if point[0] == "cut" else 3 for point in ring)
        assert sum(1 for a in angles if a == 6) == 2 * (len(ring) - 3)
        faces.append((tuple(ring), angles))
    for i, setback in enumerate(setbacks):
        if setback:
            pentagon = tuple(old_edge_end(i, j, setbacks) for j in EMBEDDING.neighbors_cw_order(i))
            faces.append((pentagon, (5,) * 5))
    return faces


def cut_orbits(midpoint_only=False):
    """Yield representative setbacks in sixths, plus whether all cuts use midpoints."""
    permutations = []
    for mapping in nx.isomorphism.GraphMatcher(GRAPH, GRAPH).isomorphisms_iter():
        perm = tuple(mapping[i] for i in VERTICES)
        vertex_images = [image_mask(s, perm) for s in range(1 << len(VERTICES))]
        edge_images = [EDGE_NUMBER[tuple(sorted((mapping[u], mapping[v])))] for u, v in EDGES]
        permutations.append((vertex_images, edge_images))
    assert len(permutations) == 120 and len(TRIANGLES) == 20
    for selected in range(1 << len(VERTICES)):
        if min(vp[selected] for vp, _ in permutations) != selected:
            continue
        if midpoint_only:
            yield cut_distances(selected, 0), True
            continue
        stabilizer = [ep for vp, ep in permutations if vp[selected] == selected]
        seen = set()
        # Free lengths reduce to the choice of which cuts exceed one half.
        high = selected
        while True:
            if all(not (high >> v & 1 and high & NEIGHBORS[v]) for v in VERTICES):
                setback = cut_distances(selected, high)
                faces = develop(setback)
                if faces:
                    gaps = sum(1 << j for j, (u, v) in enumerate(EDGES)
                               if setback[u] and setback[v] and setback[u] + setback[v] < 6)
                    representative = min(image_mask(gaps, ep) for ep in stabilizer)
                    if representative not in seen:
                        seen.add(representative)
                        # Prefer the midpoint model whenever it gives the same face map.
                        if not gaps:
                            setback = cut_distances(selected, 0)
                            assert develop(setback) == faces
                        yield setback, gaps == 0
            if not high:
                break
            high = (high - 1) & selected


def enumerate_types():
    from parquet_rim10_search_topology import map_code
    from parquet_sixty_trivalent_sweep import fingerprint

    types = []
    for setback, midpoint in cut_orbits():
        faces = develop(setback)
        types.append(dict(id=fingerprint(map_code(faces, seed=None)),
                          pentagons=sum(bool(t) for t in setback),
                          midpoint_type=midpoint, setbacks_in_sixths=setback))
    assert len({row["id"] for row in types}) == len(types)
    return types


def run():
    types = enumerate_types()
    with gzip.open(ROOT / "output/parquet-pass-5-maps.jsonl.gz", "rt") as stream:
        archive = {json.loads(line)["id"] for line in stream}
    summary = dict(total=len(types), midpoint_types=sum(row["midpoint_type"] for row in types),
                   pentagon_bearing_in_archive=sum(row["id"] in archive for row in types),
                   by_pentagon_count=dict(sorted(Counter(row["pentagons"] for row in types).items())))
    return dict(summary=summary, icosahedron_edges=EDGES, types=types)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="write all witnesses to this JSON file")
    args = parser.parse_args()
    report = run()
    if args.output:
        args.output.parent.mkdir(exist_ok=True, parents=True)
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["summary"], indent=2))
