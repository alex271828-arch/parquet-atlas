"""Recover all exceptional PP types directly from finite maximal fan arrays.

Python 3.10+, standard library.  Run
    python3 -B exceptional.py fans.json exceptional.json
Optionally append --certs lengths.json to save a planar metric certificate
per output, or --verify lengths.json to replay existing certificates.

No type list is read.  Uses routines adapted from the project's maps.py,
mix.py (exact double description), golden.py (equilibrium and certificates),
and early.py (certification of planar tilings by boundary cancellation).
"""

import argparse
import json
from collections import Counter, defaultdict
from functools import cache, lru_cache, reduce
from itertools import combinations
from math import gcd, lcm
from operator import or_
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


# Pryakhin words in the order of Parquet Polyhedra, first sixteen passes.
def necklace(w):
    return min(q[i:] + q[:i] for q in (w, w[::-1]) for i in range(len(w)))


SPECIAL = [
    (5, 30, 6, 6, 30, 30, 6, 6, 30),
    (5, 30, 3, 30, 30, 3, 30),
    (3, 30, 30, 6, 6, 30, 5, 30),
    (3, 30, 5, 5, 5, 30),
    (6, 6, 30, 5, 5, 5, 30),
    (6,) + (12,) * 10,
    (6, 6, 12, 12) * 2,
    ((6,) + (12,) * 4) * 2,
    (6, 12, 12, 6) + (12,) * 6,
    (6, 12, 12) * 3,
    (4, 12, 12, 4, 12, 12, 12, 12),
    (3, 12, 4, 4, 12),
    (6, 6, 12, 4, 4, 12),
    (4, 12, 12, 4, 12, 6, 12),
    (3, 12, 12) * 2,
    (3, 12, 12, 6, 6, 12, 12),
]
ORDINARY = [(3, 6) * 2, (3, 3, 6, 6), (3, 6, 6, 6, 6)]
PASS = {necklace(w): i for i, w in enumerate(SPECIAL + ORDINARY, 1)}


def rings(c):
    seen = set()
    for d in range(len(c)):
        if d in seen:
            continue
        s = []
        while d not in seen:
            s.append(d)
            seen.add(d)
            d = c[d][1]
        assert d == s[0]
        yield s


def ids(c):
    table = {d: i for i, d in enumerate(d for d, (_, _, t) in enumerate(c) if d < t)}
    return [table[min(d, t)] for d, (_, _, t) in enumerate(c)]


def _orient(faces):
    """Check incidences and orient adjacent faces oppositely along every edge."""
    edges = {}
    vertices = []
    for i, face in enumerate(faces):
        ring = [v for v, k in face]
        vertices.append(set(ring))
        if len(ring) < 3 or len(vertices[i]) != len(ring):
            raise ValueError("a face must be a simple polygon")
        if any(type(k) is not int or k < 3 for v, k in face):
            raise ValueError("corner labels must be integers at least three")
        for u, v in zip(ring, ring[1:] + ring[:1]):
            edges.setdefault(frozenset((u, v)), []).append((i, u))

    dual = [[] for _ in faces]
    shared = {}
    for edge, uses in edges.items():
        if len(uses) != 2:
            raise ValueError("each edge needs precisely two incident faces")
        (i, u), (j, v) = uses
        shared[i, j] = edge
        dual[i].append((j, u == v))
        dual[j].append((i, u == v))

    # Two distinct maximal faces can meet only in a vertex or a common edge.
    for i, j in combinations(range(len(faces)), 2):
        common = vertices[i] & vertices[j]
        if len(common) > 1 and common != shared.get((i, j)):
            raise ValueError("improper face intersection")
    if not faces or len(set.union(*vertices)) - len(edges) + len(faces) != 2:
        raise ValueError("Euler characteristic must equal two")

    flip = {0: False}
    queue = [0]
    for i in queue:
        for j, same in dual[i]:
            want = flip[i] ^ same
            if j not in flip:
                flip[j] = want
                queue.append(j)
            elif flip[j] != want:
                raise ValueError("inconsistent orientation")
    if len(flip) != len(faces):
        raise ValueError("disconnected face map")
    return [face[::-1] if flip[i] else face for i, face in enumerate(faces)]


def _darts(faces):
    labels, following, edges = [], [], {}
    for face in faces:
        base = len(labels)
        for i, (v, k) in enumerate(face):
            j = (i + 1) % len(face)
            edges[v, face[j][0]] = base + i
            labels.append(k)
            following.append(base + j)
    twin = [edges[v, u] for u, v in edges]

    # The permutation next after twin goes around a single vertex.
    # Each vertex needs exactly one cycle, containing at least three darts.
    unseen = set(range(len(labels)))
    seen_vertices = set()
    for (v, _), d in edges.items():
        if d not in unseen:
            continue
        if v in seen_vertices:
            raise ValueError("disconnected vertex link")
        seen_vertices.add(v)
        degree = 0
        while d in unseen:
            unseen.remove(d)
            degree += 1
            d = following[twin[d]]
        if degree < 3:
            raise ValueError("a vertex needs at least three incident faces")
    return labels, following, twin


def _traverse(labels, following, twin, root, best):
    """Number darts on discovery, exploring the face successor before the twin."""
    index = [-1] * len(labels)
    index[root] = 0
    queue, rows = [root], []
    tied = best is not None
    for i, d in enumerate(queue):
        a, b = following[d], twin[d]
        for e in (a, b):
            if index[e] < 0:
                index[e] = len(queue)
                queue.append(e)
        row = (labels[d], index[a], index[b])
        if tied and row > best[i]:
            return best
        tied = tied and row == best[i]
        rows.append(row)
    return tuple(rows)


def canonical(faces):
    """Return the least full tuple of (label, next, twin) rows.

    Each face is a cycle of (vertex, label) pairs. Vertex names are hashable.
    Input cycles may be reversed independently. Incidence is checked here,
    while angle budgets, allowed words and realizability are separate tests.

    An isomorphism fixes the traversal once its root and orientation are given.
    Conversely, identical rows identify every corner and both permutations.
    Only a dart carrying the minimum label can start the least traversal.
    """
    oriented = _orient([tuple(face) for face in faces])
    best = None
    for cycles in (oriented, [face[::-1] for face in oriented]):
        labels, following, twin = _darts(cycles)
        minimum = min(labels)
        for d, k in enumerate(labels):
            if k == minimum:
                best = _traverse(labels, following, twin, d, best)
    return best


def polyint(p, y, bits):
    """Evaluate p(y/2**bits) with denominator 2**(bits*degree)."""
    a = p[-1]
    for i, u in enumerate(reversed(p[:-1]), 1):
        a = a * y + (u << (bits * i))
    return a


def det(m):
    if len(m) == 1:
        return m[0][0]
    return sum(
        (-1) ** i * a * det([r[:i] + r[i + 1 :] for r in m[1:]])
        for i, a in enumerate(m[0])
        if a
    )


class Field:
    """x = 2 cos(2 pi/m), with m=12 or 30. Work in Z[x]."""

    def __init__(self, m):
        self.m = m
        self.p = {12: (-3, 0, 1), 30: (1, -4, -4, 1, 1)}[m]
        self.d = len(self.p) - 1
        self.O = (0,) * self.d
        self.I = (1,) + self.O[1:]
        self.x = (0, 1) + self.O[2:]
        # Unique root in (3/2,2), derivative positive throughout.
        self.y, self.b = 3, 1
        while self.b < 56:
            self.refine()

    def refine(self):
        self.y = 2 * self.y + 1
        self.b += 1
        v = polyint(self.p, self.y, self.b)
        assert v
        if v > 0:
            self.y -= 1

    def sign(self, a):
        if a == self.O:
            return 0
        if all(x >= 0 for x in a):
            return 1
        if all(x <= 0 for x in a):
            return -1
        while True:
            v = polyint(a, self.y, self.b)
            # Bound the derivative between the dyadic approximation and x.
            err = sum(i * abs(z) * 2 ** (i - 1) for i, z in enumerate(a) if i) << (
                (self.d - 2) * self.b
            )
            if abs(v) > err:
                return (v > 0) - (v < 0)
            self.refine()

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    @lru_cache(maxsize=4096)
    def mul(self, a, b):
        if a == self.O or b == self.O:
            return self.O
        if a == self.I:
            return b
        if b == self.I:
            return a
        c = [0] * (2 * self.d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    c[i + j] += x * y
        for k in range(len(c) - 1, self.d - 1, -1):
            for j, z in enumerate(self.p[:-1]):
                c[k - self.d + j] -= c[k] * z
        return tuple(c[: self.d])

    def dot(self, L, row):
        v = self.O
        for i, a in row.items():
            v = self.add(v, self.mul(L[i], a))
        return v

    def normalized(self, L):
        # Rationalize the leading entry by the adjugate of its multiplication map.
        a = next(v for v in L if v != self.O)
        if any(a[1:]):
            cols = [
                self.mul(a, tuple(int(j == i) for j in range(self.d)))
                for i in range(self.d)
            ]
            b = tuple(
                (-1) ** i * det([list(c[1:]) for j, c in enumerate(cols) if j != i])
                for i in range(self.d)
            )
            assert self.mul(a, b)[0] and not any(self.mul(a, b)[1:])
            if self.sign(b) < 0:
                b = self.sub(self.O, b)
            L = [self.mul(v, b) for v in L]
        g = gcd(*(x for v in L for x in v))
        return [tuple(x // g for x in v) for v in L]

    def closure(self, c):
        edge = {d: i for i, d in enumerate(j for j, (_, _, t) in enumerate(c) if j < t)}
        seen = set()
        rows = []
        for d in range(len(c)):
            if d in seen:
                continue
            ring = []
            k = d
            while k not in seen:
                seen.add(k)
                a, n, t = c[k]
                ring.append((a, edge[min(k, t)]))
                k = n
            assert k == d
            m = lcm(*(a for a, i in ring))
            h = {3: self.sub(self.O, self.I), 4: self.O, 6: self.I, self.m: self.x}[m]
            x, y = self.I, self.O
            u, v = {}, {}
            for a, i in ring:
                for _ in range(m // a):
                    x, y = self.sub(self.O, y), self.add(x, self.mul(h, y))
                if x != self.O:
                    u[i] = x
                if y != self.O:
                    v[i] = y
            assert (x, y) == (self.I, self.O)
            rows.extend((u, v))
        return rows

    def rays(self, n, rows):
        R = {1 << i: [self.I if j == i else self.O for j in range(n)] for i in range(n)}
        for row in rows:
            new = {}
            pos = []
            neg = []
            for s, x in R.items():
                z = self.dot(x, row)
                if z == self.O:
                    new[s] = x
                elif self.sign(z) > 0:
                    pos.append((s, x, z))
                else:
                    neg.append((s, x, z))
            for s, x, z in pos:
                for t, y, w in neg:
                    u = s | t
                    if any((r & ~u) == 0 and r != s and r != t for r in R):
                        continue
                    assert u not in new
                    v = [self.sub(self.mul(z, b), self.mul(w, a)) for a, b in zip(x, y)]
                    new[u] = self.normalized(v)
            R = new
        assert reduce(or_, R, 0) == (1 << n) - 1
        for s, x in R.items():
            assert all(self.sign(v) == ((s >> i) & 1) for i, v in enumerate(x))
            assert all(self.dot(x, row) == self.O for row in rows)
        return R


def prism(w):
    m = len(w)
    faces = [list(zip(range(m), w)), list(zip(range(m, 2 * m), w))]
    for i in range(m):
        j = (i + 1) % m
        faces.append(list(zip((i, j, j + m, i + m), (4,) * 4)))
    return canonical(faces)


def two_cut_six():
    faces = [list(zip(range(12), (12,) * 12)), list(zip(range(12, 24), (12,) * 12))]
    for i in range(12):
        j = (i + 1) % 12
        w = (6, 6, 3, 3) if i % 2 else (3, 3, 6, 6)
        faces.append(list(zip((i, j, j + 12, i + 12), w)))
    return canonical(faces)


def shortened_edges(c):
    # Traverse the rim around a pole. In each lateral Z take the short side.
    bydart = {i: s for s in rings(c) for i in s}
    rim = next(s for s in bydart.values() if len(s) == 12)
    edge = ids(c)
    for i in rim:
        panel = bydart[c[i][2]]
        (j,) = [d for d in panel if c[d][0] == c[c[d][1]][0] == 6]
        yield edge[j]


def shortened_allowed(edges, mask):
    J = [i for i, e in enumerate(edges) if mask >> e & 1]
    if len(J) <= 2:
        return len(J) == 2 and J[1] - J[0] == 6
    gaps = [(j - J[i - 1]) % 12 for i, j in enumerate(J)]
    if any(12 % k or k >= 6 for k in gaps):
        return False
    word = tuple(12 // k for k in gaps)
    return len(set(word)) == 1 or necklace(word) in PASS


def quotient(c, stars, edge, mask, cutoff=16):
    """First apply the word tests, then collapse zero primal edges."""
    keep = []
    earliest = 99
    for s in stars:
        active = [i for i, d in enumerate(s) if mask >> edge[d] & 1]
        if len(active) < 3:
            assert len(active) != 1
            continue
        entries = []
        for i, j in enumerate(active):
            # Each surviving corner takes the turns after the previous
            # surviving side, including the turn into its own side.
            deg = sum(
                360 // c[s[j - h]][0] for h in range((j - active[i - 1]) % len(s))
            )
            assert 0 < deg < 180
            if 360 % deg:
                return None
            entries.append((s[j], 360 // deg))
        w = tuple(v for _, v in entries)
        if len(set(w)) > 1:
            k = PASS.get(necklace(w))
            if k is None:
                return None
            earliest = min(earliest, k)
        keep.append(entries)
    if len(keep) < 4 or earliest > cutoff:
        return None
    par = list(range(len(c)))

    def root(i):
        while par[i] != i:
            i = par[i]
        return i

    def unite(i, j):
        i, j = root(i), root(j)
        par[max(i, j)] = min(i, j)

    for d, (_, n, t) in enumerate(c):
        unite(d, c[t][1])
        if not mask >> edge[d] & 1:
            unite(d, n)
    code = canonical([[(root(d), v) for d, v in face] for face in keep])
    return earliest, code


def host_maps(hosts):
    if isinstance(hosts, dict):
        hosts = hosts.items()
    else:
        hosts = enumerate(hosts, 1)
    for name, c in hosts:
        if any(k in (12, 30) for k, _, _ in c):
            yield str(name), c, False
        else:
            # In the finite input a 12- or 30-degree gap can only arise
            # from one of the special compasses. Check without rounding.
            for s in rings(c):
                assert all(720 % c[i][0] == 0 for i in s)
                t = [720 // c[i][0] for i in s]
                for j in range(len(t)):
                    a = 0
                    for x in t[j:] + t[:j]:
                        a += x
                        assert a not in (24, 60)
                        if a > 60:
                            break
    yield "dodecagonal prism", prism((12,) * 12), False
    yield "two-cut order 6", two_cut_six(), True


def enumerate_types(hosts, report=False, source=None, placements=None):
    accepted = {}
    angular = set()
    rejected = set()
    for name, c, slab in host_maps(hosts):
        F = Field(max(j for j, n, o in c))
        assert all(360 % j == 0 for j, n, o in c)
        rays = F.rays(len(c) // 2, F.closure(c))
        masks = {0}
        for s in rays:
            masks |= {m | s for m in masks}
        short = list(shortened_edges(c)) if slab else None
        stars, edge = list(rings(c)), ids(c)
        found = {}
        admitted = set()
        for mask in sorted(masks):
            z = quotient(c, stars, edge, mask, 19 if placements is not None and name == "dodecagonal prism" else 16)
            if not z:
                continue
            p, code = z
            if p > 16:
                placements[code].setdefault(name, mask)
                continue
            found[code] = p
            if slab and not shortened_allowed(short, mask):
                rejected.add(code)
            else:
                admitted.add(code)
                if placements is not None:
                    placements[code].setdefault(name, mask)
                if source is not None:
                    source.setdefault(code, (name, mask, p))
        if report:
            print(
                name,
                len(rays),
                "rays,",
                len(masks),
                "supports,",
                len(found),
                "angular,",
                len(admitted),
                "admissible,",
                len(admitted - accepted.keys()),
                "new",
            )
        for code in admitted:
            accepted[code] = found[code]
        angular.update(found)
    # Any mixed prism word in the dictionary occurs among these outputs.
    # This also handles all bare prisms on the 30-direction compass.
    assert all(prism(w) in accepted for w in SPECIAL)
    assert angular - accepted.keys() == rejected
    if report:
        print(len(angular), "angular types,", len(rejected), "excluded by shortening")
        print(
            "First sixteen passes:",
            *[Counter(accepted.values())[i] for i in range(1, 17)],
        )
    return sorted(accepted)


# A unit triangle/square dissection in the basis 1,z,z²,z³, z = exp(i*pi/6).
HALF = (
    (1, 0, 0, 0),
    (0, 1, 0, 0),
    (0, 0, 1, 0),
    (0, 0, 0, 1),
    (-1, 0, 1, 0),
    (0, -1, 0, 1),
)
VECTORS = HALF + tuple(tuple(-a for a in d) for d in HALF)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def closed(lengths):
    return not any(
        sum(a * b for a, b in zip(col, lengths, strict=True)) for col in zip(*VECTORS)
    )


@cache
def tiles(lengths):
    """Subtract positively oriented tile boundaries until nothing remains.

    Equality of the directed chains proves tiling by winding number.
    A failed proposal aborts. It cannot remove a candidate.
    """
    p = (0,) * 4
    boundary = set()
    for d, n in enumerate(lengths):
        for _ in range(n):
            boundary.add((p, d))
            p = add(p, VECTORS[d])
    assert p == (0,) * 4 and boundary
    # The polygon lies in a square of side at most its perimeter. A
    # positive tile has area above 1/3, giving a finite sanity bound.
    bound = 3 * len(boundary) ** 2
    while boundary:
        bound -= 1
        assert bound >= 0
        outgoing = defaultdict(list)
        for p, d in boundary:
            outgoing[p].append(d)
        angle, p, d = min(
            ((k + 6 - j) % 12, q, j)
            for a, k in boundary
            for q in (add(a, VECTORS[k]),)
            for j in outgoing[q]
        )
        assert 2 <= angle <= 5
        n = 4 if angle == 3 else 3
        start = p
        for i in range(n):
            k = (d + i * (12 // n)) % 12
            q = add(p, VECTORS[k])
            if (p, k) in boundary:
                boundary.remove((p, k))
            else:
                reverse = (q, (k + 6) % 12)
                assert reverse not in boundary
                boundary.add(reverse)
            p = q
        assert p == start


def remainder(f, g):
    f = list(f)
    while len(f) >= len(g):
        top = f[-1]
        for j, v in enumerate(reversed(g), 1):
            f[-j] -= top * v
        lead = f.pop()
        assert lead == 0
    return f


@lru_cache(None)
def phi(n):
    # X^n-1 divided by all factors for proper divisors.
    p = [-1] + [0] * (n - 1) + [1]
    for k in range(1, n):
        if n % k:
            continue
        q = phi(k)
        quotient = []
        while len(p) >= len(q):
            t = p[-1]
            quotient.append(t)
            for j, v in enumerate(reversed(q), 1):
                p[-j] -= t * v
            lead = p.pop()
            assert lead == 0
        assert not any(p)
        p = quotient[::-1]
    return p


def positive(a, b):
    if a * b >= 0:
        return a > 0 or b > 0
    return (a > 0) == (a * a > 5 * b * b)


def verify(rows, weights):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    K, n, o = zip(*rows)
    small = [d for d, t in enumerate(o) if d < t]
    assert len(weights) == len(small)
    for a, b in weights:
        assert type(a) is type(b) is int and positive(a, b)
    length = {d: w for i, w in zip(small, weights) for d in (i, o[i])}
    seen = set()
    for d in range(len(n)):
        if d in seen:
            continue
        start = d
        labels, edge = [], []
        while d not in seen:
            seen.add(d)
            labels.append(K[d])
            edge.append(length[d])
            d = n[d]
        assert d == start
        N = lcm(5, *labels)
        p = [0] * N
        j = 0
        for k, (a, b) in zip(labels, edge):
            j += N // k
            p[j % N] += a + b
            p[(j + N // 5) % N] += 2 * b
            p[(j - N // 5) % N] += 2 * b
        assert j == N and not any(remainder(p, phi(N)))
        if len(set(labels)) > 1 and 30 in labels:
            w = labels + labels[:2]
            for i, j in enumerate(labels):
                if j == 3:
                    assert labels[i - 1] == w[i + 1] == 30 and edge[i - 1] == edge[i]
                elif j == w[i + 1] == 6:
                    assert labels[i - 1] == w[i + 2] == 30
                    assert edge[i - 1] == edge[(i + 1) % len(edge)]
        if len(set(labels)) > 1 and 12 in labels:
            side = [0] * 12
            i = 0
            for k, (a, b) in zip(labels, edge):
                assert b == 0 and 12 % k == 0
                i += 12 // k
                side[i % 12] = a
            assert i == 12
            tiles(tuple(side))
    return True


# Solver arithmetic in Z[t], t=(1+sqrt(5))/2.  Each row can be
# multiplied by a common positive scalar, so it needs no denominators.
Z, I, T, R = (0, 0), (1, 0), (0, 1), (-1, 1)


def sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * (c + d)


def pos(x):
    return positive(2 * x[0] + x[1], x[1])


def directions(m):
    # X^r = sum coeff[i] X^i for a primitive m-th root exp(2pi i/m).
    neg = (-1, 0)
    if m in (3, 4, 5, 6, 10):
        coeff = (neg, {3: neg, 4: Z, 5: R, 6: I, 10: T}[m])
    elif m == 16:
        coeff = (neg,) + (Z,) * 7
    else:
        coeff = (neg,) + {8: (Z, Z, Z), 12: (Z, I, Z), 20: (Z, T, Z), 30: (R, R, R)}[m]
    v = (I,) + (Z,) * (len(coeff) - 1)
    d = []
    for _ in range(m):
        d.append(v)
        v = tuple(sub(x, mul(c, sub(Z, v[-1]))) for x, c in zip((Z,) + v[:-1], coeff))
    assert v == d[0]
    return d


def solve(rows):
    K, n, o = zip(*rows)
    ids = {d: j for j, d in enumerate(i for i, t in enumerate(o) if i < t)}
    A = []
    seen = set()
    for d in range(len(n)):
        if d in seen:
            continue
        w, e = [], []
        while d not in seen:
            seen.add(d)
            w.append(K[d])
            e.append(ids[min(d, o[d])])
            d = n[d]
        m = lcm(*w)
        v = directions(m)
        j = 0
        a = []
        for t in w:
            j += m // t
            a.append(v[j % m])
        assert j == m
        A.extend({i: x for i, x in zip(e, col) if x != Z} for col in zip(*a))
        if m == 30 and len(set(w)) > 1:
            for i, t in enumerate(w):
                if t == 3:
                    A.append({e[i - 1]: I, e[i]: (-1, 0)})
                if t == w[(i + 1) % len(w)] == 6:
                    A.append({e[i - 1]: I, e[(i + 1) % len(e)]: (-1, 0)})

    def reduce_row(row):
        g = gcd(*(u for z in row.values() for u in z))
        return {i: (a // g, b // g) for i, (a, b) in row.items() if a or b}

    B = {}

    def eliminate(x, p, y):
        if p not in x:
            return x
        return reduce_row(
            {
                j: sub(mul(y[p], x.get(j, Z)), mul(x[p], y.get(j, Z)))
                for j in x.keys() | y.keys()
            }
        )

    def pivot(row, p):
        a, b = row[p]
        h = (a + b, -b)
        if not pos(mul(h, row[p])):
            h = sub(Z, h)
        row = reduce_row({j: mul(h, z) for j, z in row.items()})
        assert row[p][0] > 0 and row[p][1] == 0
        for i in B:
            B[i] = eliminate(B[i], p, row)
        B[p] = row

    for row in sorted(A, key=len):
        for j in list(row):
            if j in B:
                row = eliminate(row, j, B[j])
        if row:
            pivot(row, min(row))

    # Zero objective dual simplex on lengths 1+z, z>=0.
    while True:
        x = [(1, 0, 1)] * len(ids)
        for i in sorted(B):
            a, b = map(sum, zip(*B[i].values()))
            if pos((a, b)):
                break
            den = B[i][i][0]
            x[i] = (den - a, -b, den)
        else:
            den = lcm(*(d for a, b, d in x))
            weights = [((2 * a + b) * den // d, b * den // d) for a, b, d in x]
            g = gcd(*(j for z in weights for j in z))
            return [(a // g, b // g) for a, b in weights]
        row = B.pop(i)
        entering = [j for j, z in row.items() if not pos(z)]
        if not entering:
            raise ValueError("no positive balance")
        pivot(row, min(entering))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--certs", type=Path)
    g.add_argument("--verify", type=Path)
    a = p.parse_args()
    hosts = json.loads(a.input.read_text())
    codes = enumerate_types(hosts, True)
    if a.verify:
        certs = json.loads(a.verify.read_text())
    else:
        certs = [solve(code) for code in codes]
    for c, w in zip(codes, certs, strict=True):
        verify(c, w)
    print(len(codes), "types with exact positive parquet witnesses")
    a.output.write_text(json.dumps(codes, separators=(",", ":")) + "\n")
    if a.certs:
        a.certs.write_text(json.dumps(certs, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
