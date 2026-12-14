"""A sphere cut by the 15 mirror circles of the icosahedron."""

import networkx as nx
from itertools import combinations, product
from collections import Counter
from functools import lru_cache
import time

G = nx.icosahedral_graph()
p = list(range(12))
ng = {i: sorted(G[i]) for i in p}
ed = sorted(tuple(sorted(t)) for t in G.edges())
tri = [t for t in combinations(p, 3) if all(G.has_edge(*e) for e in combinations(t, 2))]
assert len(tri) == 20 and len(ed) == 30


def ix(i, j):
    return ed.index(tuple(sorted((i, j))))


def flags():
    for i, j, k in tri:
        yield ((i, j, k), (ix(j, k), ix(k, i), ix(i, j)))


flags = list(flags())
# A line through i from the edge midpoint ij goes to vertex ikl.
across = {
    (i, j): tri.index(tuple(sorted([i] + [k for k in ng[i] if k != j and not G.has_edge(j, k)])))
    for i in p
    for j in ng[i]
}
assert len(set((i, t) for (i, j), t in across.items())) == 60


# The possible rays at i are 0, the five to the triangle centres,
# the five to the edge midpoints, or one diameter. A midpoint transmits
# the line to the other endpoint. Count the choices first up to symmetry.
def hubs():
    def recurse(i, s):
        if i == 12:
            yield s
            return
        for a in [-2, -1, *ng[i], 12]:
            if all((s[j] in (i, 12)) == (a in (j, 12)) for j in ng[i] if j < i):
                yield from recurse(i + 1, s + (a,))

    yield from recurse(0, ())


sym = [
    tuple(m[i] for i in p) + (12, -2, -1)
    for m in nx.isomorphism.GraphMatcher(G, G).isomorphisms_iter()
]
assert len(sym) == 120


def order(h):
    for s in sym:
        for i in p:
            if h[s[i]] != s[h[i]]:
                if h[s[i]] < s[h[i]]:
                    return False
                break
    return True


def choices(h, hh=False):
    # b the 30 bits on edges, q the 20 triples of bits from P to V
    q = [
        tuple(h[i] == -1 or h[i] >= 0 and h[i] != 12 and across[i, h[i]] == j for i in t)
        for j, (t, e) in enumerate(flags)
    ]
    if max(map(sum, q)) < 2 + hh:
        return
    req = deny = 0
    mask = [1 << e for e in range(30)]
    for (t, edges), w in zip(flags, q):
        if not any(w):
            u = mask[edges[0]] | mask[edges[1]] | mask[edges[2]]
            mask = [(a | u if a & u else a) for a in mask]
        elif sum(w) < 3:
            if sum(w) == 1:
                a, b = [mask[e] for on, e in zip(w, edges) if not on]
                mask = [(a | b if x & (a | b) else x) for x in mask]
            for on, e in zip(w, edges):
                if on:
                    req |= 1 << e
    # When both flanking hubs go to their five Vs, this edge
    # cannot be chosen. It would be available for reduction I.
    for e, (i, j) in enumerate(ed):
        if h[i] == h[j] == -1:
            deny |= 1 << e
    fixed = 0
    free = []
    for a in set(mask):
        if a & req:
            if a & deny:
                return
            fixed |= a
        elif not a & deny:
            free.append(a)
    yield fixed, free, q


if __name__ == "__main__":
    s = time.monotonic()
    u = Counter()
    for h in hubs():
        if order(h):
            u["canonical"] += 1
            for fixed, free, q in choices(h):
                u[len(free)] += 1
                u["total"] += 1 << len(free)
    print(u, time.monotonic() - s)
