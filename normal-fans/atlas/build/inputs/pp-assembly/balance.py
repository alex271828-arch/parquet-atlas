"""Strict tangent equilibrium on a closed angle-labelled sphere.

Python 3.10+, standard library. solve(darts) returns an exact certificate.
verify(darts, cert) does not run the pivot algorithm. A positive answer
certifies equilibrium only. Check the spherical realization separately.
For exceptional mixed facets one may impose additional metric rows using
the roofs=True option for the roof constructions described in the text.
"""

from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm

# Bits index square-free products of positive roots a,b,c,d,e.
# a=sqrt(2), b=sqrt(3), c=sqrt(5), d=sqrt(2+a), e=sqrt(10+2c).
NEED = {
    3: "",
    4: "",
    5: "c",
    6: "",
    8: "a",
    10: "c",
    12: "b",
    16: "ad",
    20: "ce",
    30: "bce",
}


def normalize(z, denom=1):
    if not denom:
        raise ZeroDivisionError
    g = gcd(denom, *z)
    if denom < 0:
        g = -g
    return tuple(t // g for t in z) + (denom // g,)


class Field:
    """Internally (numerator coefficients in bit order, positive denominator)."""

    def __init__(self, roots):
        self.roots = roots
        self.n = 1 << len(roots)
        self.zero = (0,) * self.n + (1,)
        self.one = (1,) + (0,) * (self.n - 1) + (1,)
        self.radicand = {}
        for i, r in enumerate(roots):
            n = 1 << i
            z = [0] * n
            z[0] = dict(a=2, b=3, c=5, d=2, e=10)[r]
            if r == "d":
                z[1 << roots.index("a")] = 1
            if r == "e":
                z[1 << roots.index("c")] = 2
            self.radicand[n] = tuple(z)

    def cosine(self, order):
        """Twice the cosine of 2 pi/order."""
        terms = {
            3: (1, -1),
            4: (1, 0),
            5: (2, -1, ("c", 1)),
            6: (1, 1),
            8: (1, 0, ("a", 1)),
            10: (2, 1, ("c", 1)),
            12: (1, 0, ("b", 1)),
            16: (1, 0, ("d", 1)),
            20: (2, 0, ("e", 1)),
            30: (4, -1, ("c", 1), ("be", 1)),
        }
        den, c, *extra = terms[order]
        z = [0] * self.n
        z[0] = c
        for name, u in extra:
            z[sum(1 << self.roots.index(ch) for ch in name)] = u
        return normalize(z, den)

    @lru_cache(32768)
    def raw(self, x, y):
        if len(x) == 1:
            return (x[0] * y[0],)
        if not any(x) or not any(y):
            return (0,) * len(x)
        h = len(x) // 2
        a, b = x[:h], x[h:]
        c, d = y[:h], y[h:]
        z = self.raw(self.radicand[h], self.raw(b, d))
        return tuple(u + v for u, v in zip(self.raw(a, c), z)) + tuple(
            u + v for u, v in zip(self.raw(a, d), self.raw(b, c))
        )

    def norm(self, x):
        h = len(x) // 2
        a, b = x[:h], x[h:]
        z = self.raw(self.radicand[h], self.raw(b, b))
        return tuple(u - v for u, v in zip(self.raw(a, a), z))

    @lru_cache(32768)
    def raw_sign(self, x):
        if len(x) == 1:
            return (x[0] > 0) - (x[0] < 0)
        h = len(x) // 2
        a, b = self.raw_sign(x[:h]), self.raw_sign(x[h:])
        if a * b >= 0:
            return a or b
        return a * self.raw_sign(self.norm(x))

    def sign(self, x):
        return self.raw_sign(x[:-1])

    def adjugate(self, x):
        if len(x) == 1:
            return (1,), x[0]
        a, d = self.adjugate(self.norm(x))
        h = len(x) // 2
        return self.raw(a, x[:h]) + tuple(-v for v in self.raw(a, x[h:])), d

    @lru_cache(4096)
    def inverse(self, x):
        z, d = self.adjugate(x[:-1])
        return normalize(tuple(t * x[-1] for t in z), d)

    @lru_cache(16384)
    def add(self, x, y):
        if x == self.zero:
            return y
        if y == self.zero:
            return x
        a, b = x[-1], y[-1]
        return normalize(tuple(u * b + v * a for u, v in zip(x[:-1], y[:-1])), a * b)

    @lru_cache(16384)
    def neg(self, x):
        return tuple(-u for u in x[:-1]) + (x[-1],)

    @lru_cache(32768)
    def mul(self, x, y):
        if x == self.zero or y == self.zero:
            return self.zero
        if x == self.one:
            return y
        if y == self.one:
            return x
        return normalize(self.raw(x[:-1], y[:-1]), x[-1] * y[-1])

    def axpy(self, row, x, source):
        for j, b in source.items():
            c = self.add(row.get(j, self.zero), self.mul(x, b))
            if c == self.zero:
                row.pop(j, None)
            else:
                row[j] = c


@lru_cache(None)
def field(roots):
    return Field(roots)


def matrix(darts, roofs=False):
    k, n, o = zip(*darts)
    D = range(len(k))
    if sorted(n) != list(D) or not all(
        0 <= o[i] < len(k) and i != o[i] and o[o[i]] == i for i in D
    ):
        raise ValueError("not a dart permutation with fixed-point-free twin")
    ids = {d: i for i, d in enumerate(d for d in D if d < o[d])}
    done = set()
    faces = []
    roots = set()
    for d in D:
        if d in done:
            continue
        w, edges = [], []
        i = d
        while i not in done:
            done.add(i)
            w.append(k[i])
            edges.append(ids[min(i, o[i])])
            i = n[i]
        if (
            min(w) < 3
            or sum(Fraction(1, j) for j in w) != 1
            or len(set(edges)) != len(edges)
        ):
            raise ValueError("invalid node")
        order = lcm(*w)
        if order not in NEED:
            raise ValueError(f"unsupported compass {order}")
        roots.update(NEED[order])
        faces.append((order, w, edges))
    F = field("".join(sorted(roots)))
    rows = []
    for order, w, edges in faces:
        x, y = F.one, F.zero
        h = F.cosine(order)
        r, s = {}, {}
        for j, e in zip(w, edges):
            for _ in range(order // j):
                x, y = F.neg(y), F.add(x, F.mul(h, y))
            if x != F.zero:
                r[e] = x
            if y != F.zero:
                s[e] = y
        if (x, y) != (F.one, F.zero):
            raise ArithmeticError("direction recurrence")
        rows.extend([r, s])
        if roofs and order in (12, 30) and len(set(w)) > 1:
            for i, j in enumerate(w):
                if (
                    j == 6
                    and w[(i + 1) % len(w)] == 6
                    and w[i - 1] == w[(i + 2) % len(w)] == order
                ):
                    rows.append(
                        {edges[i - 1]: F.one, edges[(i + 1) % len(w)]: F.neg(F.one)}
                    )
    return F, len(ids), rows


def _solve(F, m, rows):
    # Every current row is an equation on x, normalized at a basic
    # variable. A log of row operations recovers a dual witness on demand.
    base = {}
    log = []

    def eliminate(i, j, k):
        a = rows[i].get(k)
        if a is None:
            return
        c = F.neg(a)
        F.axpy(rows[i], c, rows[j])
        log.append((i, j, c))

    def pivot(i, k):
        if rows[i][k] != F.one:
            a = F.inverse(rows[i][k])
            rows[i] = {q: F.mul(v, a) for q, v in rows[i].items()}
            log.append((i, None, a))
        for j in base.values():
            eliminate(j, i, k)
        base[k] = i

    for i in sorted(range(len(rows)), key=lambda i: len(rows[i])):
        for k in list(rows[i]):
            if k in base:
                eliminate(i, base[k], k)
        if rows[i]:
            pivot(i, min(rows[i]))

    # Dual simplex with the zero objective for D(z+1)=0, z>=0.
    # Bland's least-index rule applies to both choices.
    while True:
        x = [F.one] * m
        for k in sorted(base):
            i = base[k]
            val = F.zero
            for a in rows[i].values():
                val = F.add(val, a)
            if F.sign(val) > 0:
                break
            x[k] = F.add(F.one, F.neg(val))
        else:
            return "positive", x
        entering = [j for j, a in rows[i].items() if F.sign(a) < 0]
        if not entering:
            lam = [F.zero] * len(rows)
            lam[i] = F.one
            for a, b, c in reversed(log):
                if lam[a] == F.zero:
                    continue
                if b is None:
                    lam[a] = F.mul(lam[a], c)
                else:
                    lam[b] = F.add(lam[b], F.mul(lam[a], c))
            return "obstruction", lam
        del base[k]
        pivot(i, min(entering))


def solve(darts, *, roofs=False):
    F, m, rows = matrix(darts, roofs)
    tag, v = _solve(F, m, rows)
    return {"roots": F.roots, "kind": tag, "vector": v}


def verify(darts, cert, *, roofs=False):
    """Check a proposed certificate by exact products and signs only."""
    F, m, rows = matrix(darts, roofs)
    if cert.get("roots") != F.roots:
        return False
    try:
        v = [tuple(a) for a in cert["vector"]]
    except (TypeError, KeyError):
        return False
    if any(
        len(a) != F.n + 1 or any(type(t) != int for t in a) or a[-1] <= 0 for a in v
    ):
        return False
    v = [normalize(a[:-1], a[-1]) for a in v]
    if cert.get("kind") == "positive":
        if len(v) != m or any(F.sign(a) <= 0 for a in v):
            return False
        for row in rows:
            u = F.zero
            for i, a in row.items():
                u = F.add(u, F.mul(v[i], a))
            if F.sign(u) != 0:
                return False
        return True
    if cert.get("kind") == "obstruction":
        if len(v) != len(rows):
            return False
        w = {}
        for a, row in zip(v, rows):
            F.axpy(w, a, row)
        s = {F.sign(t) for t in w.values()}
        return 1 in s and -1 not in s
    return False


if __name__ == "__main__":
    import argparse, json

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("darts", help="JSON array of [sector label, successor, twin]")
    p.add_argument("--roofs", action="store_true")
    p.add_argument("--check", help="JSON certificate to check instead of solving")
    a = p.parse_args()
    with open(a.darts) as f:
        c = json.load(f)
    if a.check:
        with open(a.check) as f:
            cert = json.load(f)
    else:
        cert = solve(c, roofs=a.roofs)
    if not verify(c, cert, roofs=a.roofs):
        raise SystemExit("invalid certificate")
    print(json.dumps(cert, separators=(",", ":")))
