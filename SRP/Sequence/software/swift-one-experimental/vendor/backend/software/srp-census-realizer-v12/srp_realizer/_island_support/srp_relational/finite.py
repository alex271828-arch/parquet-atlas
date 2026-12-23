"""Selected v6 definitions; see ../PROVENANCE.json for the exact source."""
from itertools import combinations
from srp_realizer._island_support.srp_exact.polygon import chord_squared


def metric_graph(faces):
    graph = {}
    for face in faces:
        for i, j in combinations(range(len(face)), 2):
            u, v = face[i], face[j]
            distance = chord_squared(len(face), j-i)
            graph.setdefault(u, {}).setdefault(v, []).append(distance)
            graph.setdefault(v, {}).setdefault(u, []).append(distance)
    return graph

