"""Finite assembly from a maximal normal fan. Standard Python 3.10 or later."""

from maps import _traverse
from tiles import rings


def bit_indices(x):
    while x:
        y = x & -x
        yield y.bit_length() - 1
        x -= y


def accepts(gen, m):
    if not m:
        return 0 in gen
    u = 0
    for q in gen:
        if q & m == q:
            u |= q
    return u == m


def act(m, p):
    return sum(1 << p[i] for i in bit_indices(m))


def orbit(m, group):
    return sorted({act(m, p) for p in group})


def canon(rows):
    k, n, o = zip(*rows)
    prev = {a: i for i, a in enumerate(n)}
    rev = [n[o[prev[d]]] for d in range(len(k))]
    v = min(k)
    best = None
    for a, b in [(n, o), (prev, rev)]:
        for d, x in enumerate(k):
            if x == v:
                best = _traverse(k, a, b, d, best)
    return best


class Host:
    def __init__(self, rows):
        k, n, o = zip(*rows)
        self.k = k
        self.o = o
        self.n = n
        self.stars = list(rings(n))
        self.at = {}
        self.node = {}
        self.angle = {}
        self.id = {}
        j = 0
        for d, e in enumerate(o):
            if d < e:
                self.id[d] = self.id[e] = j
                j += 1
        for i, s in enumerate(self.stars):
            a = 0
            for d in s:
                self.node[d] = i
                self.at[i, a] = d
                self.angle[d] = a
                a += 720 // k[n[d]]
            assert a == 720

    def turn(self, d, a):
        return self.at.get((self.node[d], (self.angle[d] + a) % 720))

    def path(self, d, b):
        q = 0
        while d is not None:
            h = 1 << self.id[d]
            if q & h:
                break
            q |= h
            if self.o[d] == b:
                return q
            d = self.turn(self.o[d], 360)
        raise ValueError("Wall does not end where prescribed")

    def lift(self, c, place, opening, bevel):
        _h, sign, *image = place
        k, n, o = zip(*c)
        assert all(self.turn(image[d], sign * (720 // k[u])) == image[u] for d, u in enumerate(n))
        fixed = 0
        for d, e in enumerate(o):
            if d < e:
                q = self.path(image[d], image[e])
                assert not fixed & q
                fixed |= q
        extra = []
        cells = list(rings([n[d] for d in o]))
        for i in opening:
            x, y = [image[t] for t in cells[i] if k[t] == 3]
            extra.append(self.path(self.turn(x, -120 * sign), self.turn(y, -120 * sign)))
        for a in bevel:
            d = self.o[image[a]]
            assert self.k[d] == 4 and self.turn(d, 360) == self.o[image[o[a]]]
            extra.append((1 << self.id[self.turn(d, 180)]) | (1 << self.id[self.turn(d, 540)]))
        u = fixed
        for q in extra:
            assert q and not q & u
            u |= q
        assert self.contract(fixed) == tuple(map(tuple, c))
        return fixed, extra

    def live(self, m):
        """The original darts in the order returned by contract(m, False)."""
        for star in self.stars:
            keep = [d for d in star if m >> self.id[d] & 1]
            if len(keep) > 2:
                yield from keep[-1:] + keep[:-1]

    def contract(self, m, canonical=True):
        jump = {}
        n = {}
        k = {}
        for s in self.stars:
            live = [d for d in s if m >> self.id[d] & 1]
            for d, b in zip(live[-1:] + live[:-1], live):
                a = (self.angle[b] - self.angle[d]) % 720
                if len(live) == 2:
                    assert a == 360
                    jump[d] = b
                else:
                    assert 0 < a < 360 and 720 % a == 0
                    n[d] = b
                    k[b] = 720 // a
        new = {d: i for i, d in enumerate(n)}
        rows = []
        for d in n:
            q = self.o[d]
            while q in jump:
                q = self.o[jump.pop(q)]
            rows.append((k[d], new[n[d]], new[q]))
        assert not jump
        return canon(rows) if canonical else rows
