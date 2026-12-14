"""Decide angular lift existence for full cores with one polygon and 11 singletons.

Around the polygon its k-cycle and the neighbors' cyclic d-list bound
an annulus. Its edges crossing between these cycles are monotone in both
orders. Every sector advances one or both indices by one. The other faces
are triangles inherited from the triangulation.
"""
from functools import lru_cache
from itertools import combinations
import json
import networkx as nx

from parquet_rigid_host_lifts import all_hosts, DIRECTORY


def annulus(graph, pole, k):
    _, embedding = nx.check_planarity(graph)
    outer = list(embedding.neighbors_cw_order(pole))
    d = len(outer)
    polygon_angle = 108 if k == 5 else 90
    initial = [polygon_angle] * k + [(graph.degree(v)-2)*60 for v in outer]
    quads = [(90,)*4] + [tuple(120 if j in obtuse else 60 for j in range(4))
                           for obtuse in combinations(range(4), 2)]

    @lru_cache(None)
    def visit(i, j, current, run):
        if j == d:
            return () if i == k else None
        for di, dj in ((1, 1), (1, 0), (0, 1)):
            a, b = i+di, j+dj
            if a > k or b > d or (b == d and a != k):
                continue
            # At a fixed outer vertex spokes cannot encircle the inner rim.
            if not dj and run + 1 >= k:
                continue
            locations = [i % k]
            if di:
                locations.append(a % k)
            if dj:
                locations.append(k+b % d)
            locations.append(k+j)
            for angles in (quads if di and dj else [(60,)*3]):
                totals = list(current)
                for index, angle in zip(locations, angles):
                    totals[index] += angle
                if any(totals[z] >= 360 for z in locations):
                    continue
                # Only the starting and as-yet uncompleted vertices recur.
                for z in locations:
                    if (0 < z < min(a,k)) or (k < z < k+b):
                        totals[z] = 0
                tail = visit(a, b, tuple(totals), 0 if dj else run+1)
                if tail is not None:
                    return ((di, dj, angles),) + tail
        return None

    steps = visit(0, 0, tuple(initial), 0)
    if steps is None:
        return None
    return dict(pole=pole, rim=k, outer=outer, steps=steps)


def main():
    result = {}
    for host in all_hosts():
        graph = nx.from_graph6_bytes(host.encode())
        high = [v for v in graph if graph.degree(v) > 5]
        if len(high) > 1:
            continue
        options = {}
        for k in (4, 5):
            for pole in (high or list(graph)):
                witness = annulus(graph, pole, k)
                if witness:
                    options[k] = witness
                    break
        result[host] = options
    print([(host, sorted(data)) for host, data in result.items()])
    (DIRECTORY/'one-polygon-sector.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    main()
