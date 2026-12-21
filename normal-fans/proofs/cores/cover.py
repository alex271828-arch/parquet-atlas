"""Finite chamber templates, conflicts, forced reverse paths and exclusions."""

from tiles import tiles, rings
from collections import defaultdict


def grid(x):
    return 3 if x == 6 else x


def bits(x):
    while x:
        b = x & -x
        x -= b
        yield b.bit_length() - 1


class Cover:
    def __init__(self, rows):
        k, n, o = zip(*rows)
        self.rows = rows
        cells = list(rings([n[d] for d in o]))
        cell = {d: i for i, r in enumerate(cells) for d in r}
        costs = [sum(720 // k[d] for d in r) - 360 * (len(r) - 2) for r in cells]
        self.count = len(cells)
        self.o = o
        self.n = n
        self.k = k

        # Flood only the interior, starting at the chambers on the inside of the boundary.
        def data(t):
            area = sum(720 // a for p, a in t) - 360 * (len(t) - 2)
            wd = sorted(a for p, a in t)
            boundary = {d for p, a in t for d in p}
            reached = {cell[d] for d in boundary}
            todo = list(reached)
            budget = area - sum(costs[i] for i in todo)
            if budget < 0:
                return
            for i in todo:
                for d in cells[i]:
                    if d in boundary:
                        continue
                    j = cell[o[d]]
                    if j not in reached:
                        budget -= costs[j]
                        if budget < 0:
                            return
                        reached.add(j)
                        todo.append(j)
            if budget or any(cell[o[d]] in reached for d in boundary):
                return
            return tuple(sorted(reached)), tuple(
                (
                    p,
                    grid(t[j - 1][1]),
                    grid(v),
                    int(wd == [5, 6, 6] and t[j - 1][1] == v == 6),
                )
                for j, (p, v) in enumerate(t)
            )

        raw = {t: a for t in tiles(rows) if (a := data(t))}

        def back(p):
            return tuple(o[d] for d in reversed(p))

        # Forbid two facing 566 triangles along their common 6--6 side.
        def mate(p, u, v, f):
            a = back(p)
            yield a, v, u, 0
            if not f:
                yield a, v, u, 1

        while True:
            allkeys = {e for c, es in raw.values() for e in es}
            bad = [
                t
                for t, (c, es) in raw.items()
                if any(not any(m in allkeys for m in mate(*e)) for e in es)
            ]
            if not bad:
                break
            for t in bad:
                del raw[t]
        self.tiles = list(raw)
        col = [0] * len(cells)
        opt = defaultdict(int)
        self.mask = []
        bevel = {}
        for i, (t, (c, es)) in enumerate(raw.items()):
            for u in c:
                col[u] |= 1 << i
            self.mask.append(sum(1 << u for u in c))
            for e in es:
                opt[e] |= 1 << i
            if sorted(a for p, a in t) == [4, 6, 10]:
                assert len(c) == 1
                bevel[c[0]] = i
        self.groups = []
        for r in rings(n):
            if len(r) == 4 and k[r[0]] == 4 and all(cell[d] in bevel for d in r):
                adj = [k[o[d]] for d in r]
                assert sorted(adj) == [6, 6, 10, 10] and adj[0] == adj[2], adj
                self.groups.append(sum(1 << bevel[cell[d]] for d in r))
        assert (
            sum(g.bit_count() for g in self.groups)
            == sum(self.groups).bit_count()
            == 4 * len(self.groups)
        )
        self.conf = []
        for i, (c, es) in enumerate(raw.values()):
            conf = 0
            for u in c:
                conf |= col[u]
            for e in es:
                ok = sum(opt[a] for a in mate(*e))
                for d in e[0]:
                    conf |= col[cell[o[d]]] & ~ok
            self.conf.append(conf)
