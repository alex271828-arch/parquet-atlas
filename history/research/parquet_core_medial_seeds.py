"""Blind search for simple medial cores with 4- and 5-sided site faces.

Generate plane maps with plantri 5.5, construct their medial maps, and match
the latter with the classified convex regular-faced solids. No PP register
or template-cover data is used. Run with the project's srp-filters Python.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import networkx as nx

from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_three_triangle_regular_cores import references


def face_walks(rotation):
    following = {}
    for vertex, neighbors in enumerate(rotation):
        for j, previous in enumerate(neighbors):
            following[previous, vertex] = (vertex, neighbors[(j + 1) % len(neighbors)])
    faces = []
    while following:
        start = next(iter(following))
        dart = start
        face = []
        while True:
            face.append(dart)
            dart = following.pop(dart)
            if dart == start:
                break
        faces.append(face)
    return faces


def medial(rings, faces):
    """Return the full polygon cycles, numbered by undirected edges of the core."""
    edges = {tuple(sorted(dart)) for face in faces for dart in face}
    numbers = {edge: j for j, edge in enumerate(sorted(edges))}
    polygons = [[numbers[tuple(sorted((u, v)))] for v in ring]
                for u, ring in enumerate(rings)]
    polygons.extend([numbers[tuple(sorted(dart))] for dart in face] for face in faces)
    return polygons


def positive_defects(rings, faces):
    # Original angle in degrees from an equiangular triangle, rectangle or pentagon.
    angle = {3: 60, 4: 90, 5: 108}
    sizes = {dart: len(face) for face in faces for dart in face}
    for (u, v), size in sizes.items():
        total = angle[len(rings[u])] + angle[len(rings[v])] + angle[size] + angle[sizes[v, u]]
        if total >= 360:
            return False
    return True


def marked_code(polygons):
    faces = [(tuple(ring), (len(ring),) * len(ring)) for ring in polygons]
    return map_code(faces, seed=None)


def geometric_references():
    # A Platonic solid has no two 4/5-site faces opposite at a 4-valent vertex.
    # A prism is trivalent. An antiprism has at most one nontriangle at each vertex.
    source = list(references())
    johnson = {key for key, _, _, _ in source if key.startswith("J") and key[1:].isdigit()}
    assert johnson == {f"J{i}" for i in range(1, 93)}
    solids = {}
    for key, name, faces, _ in source:
        if not {len(ring) for ring in faces} <= {3, 4, 5}:
            continue
        valences = Counter(v for ring in faces for v in ring)
        if set(valences.values()) == {4}:
            solids[marked_code(faces)] = {"identifier": key, "name": name}
    return solids


def search(plantri, labelg):
    records = []
    graph6 = []
    geometric = geometric_references()
    initial = {}
    for n in range(6, 13):
        command = [plantri, "-p", "-c2", "-m4", "-f4", "-a", str(n)]
        lines = subprocess.run(command, check=True, capture_output=True, text=True).stdout.splitlines()
        initial[n] = len(lines)
        for line in lines:
            order, embedding = line.split()
            rings = [tuple(ord(c) - ord("a") for c in word) for word in embedding.split(",")]
            assert int(order) == len(rings) == n
            if max(map(len, rings)) > 5:
                continue
            faces = face_walks(rings)
            assert min(map(len, rings)) >= 4 and {len(face) for face in faces} <= {3, 4}
            assert all(len({u for u, _ in face}) == len(face) for face in faces)
            if not positive_defects(rings, faces):
                continue
            edges = [(u, v) for u, ring in enumerate(rings) for v in ring if u < v]
            graph = nx.Graph()
            graph.add_nodes_from(range(n))
            graph.add_edges_from(edges)
            graph6.append(nx.to_graph6_bytes(graph, header=False).strip())
            records.append({
                "sites": n, "plantri_rotation": embedding,
                "pentagons": sum(len(ring) == 5 for ring in rings),
                "complementary_rectangles": sum(len(face) == 4 for face in faces),
                "regular_faced_type": geometric.get(marked_code(medial(rings, faces))),
            })
    canonical = subprocess.run([labelg, "-q"], input=b"\n".join(graph6) + b"\n",
                               capture_output=True, check=True).stdout.splitlines()
    for record, code in zip(records, canonical, strict=True):
        record["bare_graph6"] = code.decode()
    return {"initial_plane_maps_by_order": initial,
            "angular_maps": len(records), "distinct_bare_graphs": len(set(canonical)),
            "realized_plane_maps": sum(row["regular_faced_type"] is not None for row in records),
            "records": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plantri", default="plantri")
    parser.add_argument("--labelg", default="labelg")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = search(args.plantri, args.labelg)
    if args.output:
        args.output.write_text(json.dumps(data, indent=2) + "\n")
    print({key: value for key, value in data.items() if key != "records"})
    for row in data["records"]:
        if row["regular_faced_type"]:
            print(row["sites"], row["bare_graph6"], row["regular_faced_type"]["name"])
