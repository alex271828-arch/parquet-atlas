"""Profile balanced separating seams on maps from a native survivor stream."""
import collections
import json
import sys

import networkx as nx


def cyclic_key(items):
    items = tuple(items)
    reverse = items[::-1]
    return min(seq[i:] + seq[:i] for seq in (items, reverse) for i in range(len(items)))


def marked_orbits(row):
    facets = [tuple(tuple(map(int, xy.split('/'))) for xy in facet.split(','))
              for facet in row.split()[1:]]
    graph = nx.Graph()
    edge_faces = collections.defaultdict(list)
    for i, facet in enumerate(facets):
        vertices = [x for x, _ in facet]
        for a, b in zip(vertices, vertices[1:] + vertices[:1]):
            graph.add_edge(a, b)
            edge_faces[tuple(sorted((a,b)))].append(i)
    dual = [[] for _ in facets]
    for edge, (a,b) in edge_faces.items():
        dual[a].append((b,edge))
        dual[b].append((a,edge))
    face_keys = {cyclic_key(f) for f in facets}
    group = []
    for perm in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        if all(cyclic_key([(perm[x], a) for x, a in f]) in face_keys for f in facets):
            group.append(perm)
    balanced = set()
    n = len(graph)

    def is_balanced(path):
        cut = {tuple(sorted((a,b))) for a,b in zip(path, path[1:]+path[:1])}
        seen = {0}
        stack = [0]
        weight = 0
        while stack:
            a = stack.pop()
            weight += len(facets[a]) - 2
            if weight > n-1:
                return False
            for b,edge in dual[a]:
                if b not in seen and edge not in cut:
                    seen.add(b)
                    stack.append(b)
        return n-3 <= weight <= n-1

    def walk(path, seen):
        if len(path) > 2 and path[1] < path[-1] and path[0] in graph[path[-1]]:
            if is_balanced(path):
                balanced.add(min(cyclic_key([g[x] for x in path]) for g in group))
        for x in graph[path[-1]]:
            if x not in seen and x > path[0]:
                walk(path+[x], seen|{x})

    for root in graph:
        walk([root], {root})
    return collections.Counter(map(len,balanced))


if __name__ == '__main__':
    shortest = collections.Counter()
    seams = collections.Counter()
    covering = collections.Counter()
    maps = 0
    for line in sys.stdin:
        if not (line.startswith('advance ') or line.startswith('deferred ')):
            raise ValueError('expected native candidate record')
        profile = marked_orbits(line)
        maps += 1
        shortest[min(profile)] += 1
        seams.update(profile)
        covering.update(profile.keys())
    print(json.dumps(dict(maps=maps, shortest=shortest, all_seams=seams, maps_admitting=covering)))
