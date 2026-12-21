"""Translate the geometric catalogue to the exact-cover input for weave.cpp."""

from tiles import rings
from cover import bits


def prep(idx, c, f):
    k, n, o = zip(*c.rows)

    fine = list(rings([n[d] for d in o]))

    def line(*w):
        print(*w, file=f)

    def rev(p):
        return tuple(o[d] for d in reversed(p))

    # The chord must bisect the two 120 degree corners and run straight.
    def split(t):
        ls = tuple(v for p, v in t)
        if ls not in ((3, 5, 3, 5), (5, 3, 5, 3)):
            return False
        i = ls.index(3)
        t = t[i + 1 :] + t[: i + 1]
        u = rev(t[-1][0][-1:])[0]
        d = n[u]
        a = 720 // k[d]
        while a < 120:
            d = n[d]
            a += 720 // k[d]
        if a != 120:
            return False
        target = t[2][0][0]
        seen = set()
        while d not in seen:
            seen.add(d)
            x = o[d]
            y = n[x]
            a = 720 // k[y]
            while a < 120:
                y = n[y]
                a += 720 // k[y]
            if a == 120 and y == target:
                return True
            while a < 360:
                y = n[y]
                a += 720 // k[y]
            if a != 360:
                return False
            d = y
        return False

    line(idx, c.count, len(c.tiles), len(c.groups))
    for t, m in zip(c.tiles, c.mask, strict=True):
        b = int(split(t))
        # Prefer an occurrence already carrying the transverse walls of each bevel.
        v = int(
            sorted(a for p, a in t) == [3, 10, 10]
            and any(
                t[j - 1][1] == a == 10 and len(p) == 2 and k[o[p[0]]] == 4
                for j, (p, a) in enumerate(t)
            )
        )
        if v:
            # One half of a potential bevel. Both fine cells must be
            # (4,6,10) triangles, and each non-bank side must be unsplit.
            assert m.bit_count() == 2
            assert sorted(len(p) for p, a in t) == [1, 1, 2]
            assert all(sorted(k[d] for d in fine[i]) == [4, 6, 10] for i in bits(m))
        line(
            len(t),
            b,
            b + v,
            *(v for a, (p, b) in enumerate(t) for v in (p[0], o[p[-1]], t[a - 1][1])),
        )
    for group in c.groups:
        line(*bits(group))
    for m, r in zip(c.mask, c.conf):
        line(m.bit_count(), *bits(m), r.bit_count(), *bits(r))
