"""Finite assembly from a maximal normal fan. Standard Python 3.10 or later."""

from itertools import permutations
from pathlib import Path
from maps import _traverse
from tiles import rings

HOME = Path(__file__).resolve().parent


def bit_indices(x):
    while x:
        y = x & -x
        yield y.bit_length() - 1
        x -= y


def delete_redundant(masks):
    needed = []
    for m in sorted(set(masks), key=lambda m: (m.bit_count(), m)):
        if m == 0:
            needed.append(m)
            continue
        u = 0
        for q in needed:
            if q & m == q:
                u |= q
                if u == m:
                    break
        if u != m:
            needed.append(m)
    return needed


def generators(r):
    if "arcs" in r:
        lookup = {tuple(a): i for i, a in enumerate(r["arcs"])}
        nodes = sorted({a for a, b in lookup})
        assert len(nodes) == 6 and len(lookup) == 30
        gen = [0]
        for n in range(2, 7):
            for c in permutations(nodes, n):
                if min(c) == c[0]:
                    gen.append(sum(1 << lookup[i, j] for i, j in zip(c, c[1:] + c[:1])))
        return gen
    if "cubes" not in r:
        return [0] + [1 << j for j in range(len(r.get("sites", ())))]
    q = set()
    f = (1 << len(r["group"][0])) - 1
    for p, m in r["cubes"]:
        q.add(p)
        for i in bit_indices(f & ~(p | m)):
            q.add(p | 1 << i)
    return delete_redundant(q)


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


def joins(block, x, y):
    g = block["group"]
    if not all(accepts(block["gen"], v) for v in (x, y)):
        raise ValueError("Invalid summand")
    return sorted({min(orbit(x | m, g)) for m in orbit(y, g)})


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
        h, sign, *image = place
        k, n, o = zip(*c)
        assert all(
            self.turn(image[d], sign * (720 // k[u])) == image[u]
            for d, u in enumerate(n)
        )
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
            extra.append(
                self.path(self.turn(x, -120 * sign), self.turn(y, -120 * sign))
            )
        for a in bevel:
            d = self.o[image[a]]
            assert self.k[d] == 4 and self.turn(d, 360) == self.o[image[o[a]]]
            extra.append(
                (1 << self.id[self.turn(d, 180)]) | (1 << self.id[self.turn(d, 540)])
            )
        u = fixed
        for q in extra:
            assert q and not q & u
            u |= q
        assert self.contract(fixed) == tuple(map(tuple, c))
        return fixed, extra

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


def support(block, mask):
    if not 0 <= mask < (1 << len(block["bits"])) or not accepts(block["gen"], mask):
        raise ValueError("Infeasible assembly")
    return block["constant"] + sum(block["bits"][i] for i in bit_indices(mask))
