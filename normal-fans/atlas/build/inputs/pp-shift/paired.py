"""Isolated pairs of pentagonal chambers."""

from probe import *


def cells(H):
    return list(rings([H.n[d] for d in H.o]))


def pent(H):
    K = H.k
    O = H.o
    N = H.n
    q = {
        d
        for t in cells(H)
        if sorted(K[e] for e in t) == [3, 3, 4, 6]
        for d in t
        if K[d] == 4
    }
    for s in H.stars:
        if all(d in q for d in s):
            assert len(s) == 4
            yes = [d for d in s if K[O[d]] == K[N[O[d]]] == 6]
            if len(yes) != 2:
                continue
            assert H.turn(yes[0], 360) == yes[1]
            yield sum(1 << H.id[d] for d in yes)


def polygon_graph(H):
    walls = list(pent(H))
    ts = cells(H)
    owner = {d: i for i, t in enumerate(ts) for d in t}
    active = {
        i for i, t in enumerate(ts) if len(t) == 5 and all(H.k[d] == 3 for d in t)
    }
    mark = {}
    for w in walls:
        a, b = (q for q in H.o if w >> H.id[q] & 1 and H.id[q] == next(bit_indices(w)))
        center = a if H.k[a] == 4 else b
        group = []
        for d in [center, H.turn(center, 360)]:
            left = owner[d]
            right = owner[H.o[d]]
            for q in ts[right]:
                owner[q] = left
            active.add(left)
            group.append(left)
        mark[w] = tuple(sorted(group))
    adj = {i: set() for i in active}
    for q, v in enumerate(H.o):
        a = owner[q]
        b = owner[v]
        if a in active and b in active and a != b:
            adj[a].add(b)
    for w, (a, b) in mark.items():
        assert b in adj[a]
    return mark, adj


def only_iso(H):
    mark, adj = polygon_graph(H)
    return [w for w, (a, b) in mark.items() if len(adj[a]) == len(adj[b]) == 1]
