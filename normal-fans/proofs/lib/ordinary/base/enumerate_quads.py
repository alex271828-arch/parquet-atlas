"""Exhaust all-quad spheres on the nine ordinary node words.

The source is the angular alphabet alone. Side intervals use FLINT Arb. Every
contact with an endpoint used for rejection has an exact qqbar witness.
"""

import itertools
from collections import Counter
from flint import arb, ctx
from functools import cache, lru_cache
from pathlib import Path
import sys
from collections import defaultdict
from flint.types._gr import gr_real_arb_ctx

J = [3, 4, 5, 6, 8, 10]


def allwords():
    for w in itertools.product(J, repeat=4):
        d = sum(360 // i for i in w) - 360
        if d > 0:
            yield w


def canon(w):
    return min(q[i:] + q[:i] for q in (w, w[::-1]) for i in range(len(w)))


def refl(w):
    return w[:1] + w[:0:-1]


def roots(words):
    """All trivalent stars up to rotation and reflection."""
    A = [w for w in words if w[0] == 3]
    t = lambda x: 3 if x == 6 else x
    for u, v, w in itertools.product(A, repeat=3):
        if t(u[-1]) != t(v[1]) or t(v[-1]) != t(w[1]) or t(w[-1]) != t(u[1]):
            continue
        if (u, v, w) != min(
            (u, v, w),
            (v, w, u),
            (w, u, v),
            (refl(w), refl(v), refl(u)),
            (refl(u), refl(w), refl(v)),
            (refl(v), refl(u), refl(w)),
        ):
            continue
        yield (u, v, w)


ctx.prec = 205
x = {i: (arb(2) / i).cos_pi() for i in J}
s = {i: (arb(2) / i).sin_pi() for i in J}
cot = {i: x[i] / s[i] for i in J}


@cache
def const(w):
    i, j, k, l = w
    R = cot[j] + cot[k]
    Q = cot[i] + cot[l]
    return (
        x[i] * x[j],
        s[i] * s[j],
        x[k] * x[l],
        s[k] * s[l],
        R,
        Q,
        cot[i],
        cot[l],
        x[j] / s[i],
        x[k] / s[l],
        s[j] * s[k],
        x[i] / s[j] + x[l] / s[k],
    )


class Error(Exception):
    pass


class Shift(Exception):
    pass


def trans(w, z):
    A, B, C, D, R, Q, u, v, k, l, M, F = const(w)
    g = A - B * z
    o = (C - g) / D
    if z < -1 or o < -1:
        raise Shift(1)
    if z > 1 or o > 1:
        raise Shift(-1)
    for a, b in ((R, F), (Q, k + l)):
        if a * g - b <= 0:
            if a > 0:
                raise Shift(-1)
            if a < 0:
                raise Shift(1)
            raise Error
        if not a * g - b > 0:
            raise Error
    if not (-1 < z < 1 and -1 < o < 1 and -1 < g < 1):
        raise Error
    return (M * ((1 - z * z) * (1 - o * o)).sqrt() - (u * g - k) * (v * g - l)) / (
        1 - g * g
    )


def direction(t, z):
    y = z
    for i, w in enumerate(t):
        try:
            y = trans(w, y)
        except Shift as e:
            return e.args[0] * (-1) ** i
        except Error:
            return 0
    return 1 if y > z else -1 if y < z else 0


def bracket(t, n=100):
    """At each probe, the monotone return determines the side to retain.

    A failed transfer also tells which way to move inside its open domain.
    After j previous transfers the direction has changed sign j times.
    If the probe is ambiguous, retain both sides unless further probes suffice.
    """
    a, b = arb(-1), arb(1)
    for i in range(n):
        m = (a + b) / 2
        v = direction(t, m)
        if v > 0:
            a = m
        elif v < 0:
            b = m
        else:
            c, d = (m + a) / 2, (m + b) / 2
            if direction(t, c) == -1:
                b = c
            elif direction(t, d) == 1:
                a = d
            elif direction(t, c) == 1 and direction(t, d) == -1:
                a, b = c, d
            else:
                break
    return a.union(b)


def star(t):
    z = bracket(t)
    h = z
    try:
        for w in t:
            z = trans(w, z)
    except Shift:
        return -1
    except Error:
        return 0
    return int(h.overlaps(z)) * 2 - 1


BASE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BASE / "core"))
import geometry as G


@cache
def domain(w):
    """Exact open interval in the incoming side cosine."""
    i, j, k, l = w
    X = G.x
    S = G.s
    A = X[i] * X[j]
    D = S[i] * S[j]
    lo, hi = G.R(-1), G.R(1)
    q = X[k] * X[l]
    r = S[k] * S[l]
    terms = [(q - A + r, D), (r - q + A, -D)]
    for a, b, c, d in [(i, j, k, l), (j, i, l, k)]:
        f = X[b] * S[c] + X[c] * S[b]
        h = X[a] * S[c] + X[d] * S[b]
        terms.append((f * A - h, -f * D))
    for c, m in terms:
        if m.sgn() == 0:
            assert c.sgn() == 1
        elif m.sgn() == 1:
            v = -c / m
            if (v - lo).sgn() == 1:
                lo = v
        else:
            v = -c / m
            if (v - hi).sgn() == -1:
                hi = v
    assert (hi - lo).sgn() == 1
    return lo, hi


def prop(w, z):
    a, b = domain(w)
    if a == z:
        return domain(refl(w))[1]
    if b == z:
        return domain(refl(w))[0]
    return G.trans(w, z)[3]


@cache
def overlap(w, r):
    a, b = domain(w)
    u, v = domain(r)
    L = a if (a - u).sgn() == 1 else u
    H = b if (b - v).sgn() == -1 else v
    return (L, H) if (H - L).sgn() == 1 else None


@cache
def enclose(w, r):
    a, b = overlap(w, r)
    return prop(w, b), prop(w, a)


def possible(t):
    """Intersect both adjacent transfer images at each radial edge."""
    for i in range(3):
        if not overlap(t[i], refl(t[i - 1])):
            return False
    for i in range(3):
        t = t[1:] + t[:1]
        p, q, r = t
        a, b = enclose(q, refl(p))
        u, v = enclose(refl(r), p)
        if (a - v).sgn() != -1 or (b - u).sgn() != 1:
            return False
    return True


A = sorted(allwords())
use = defaultdict(list)


def typ(k):
    return 3 if k == 6 else k


for w in A:
    use[typ(w[0]), typ(w[1])].append(w)
status = Counter()


def clip01(y):
    return (1 - y * y).nonnegative_part()


def trans4(w, z):
    """Outward enclosures where a strict quadrilateral is possible.

    Clip a squared sine at zero. Near g=1 the symmetric case cancels a
    common factor, otherwise the uninformative interval [-1,1] suffices.
    """
    A, B, C, D, R, Q, u, v, k, l, M, F = const(w)
    g = A - B * z
    o = (C - g) / D
    if z <= -1 or o <= -1 or z >= 1 or o >= 1 or R * g - F <= 0 or Q * g - k - l <= 0:
        return None
    if not (
        z < 1 and o < 1 and z > -1 and o > -1 and R * g - F > 0 and Q * g - k - l > 0
    ):
        status["ambig"] += 1
    H = 1 - g * g
    if not H > 0:
        i, j, q, r = w
        if i == j and q == r and 1 + g > 0:
            t = ((1 - g) / (1 + g)).nonnegative_part().sqrt()
            a = cot[i] * t
            b = cot[q] * t
            p = (clip01(a) * clip01(b)).sqrt() - a * b
            return (z, p, o, p)
        return (z, arb(0, 1), o, arb(0, 1))
    L = (clip01(z) * clip01(o)).sqrt()
    p = (M * L - (u * g - k) * (v * g - l)) / H
    i, j, q, r = w
    y = (s[i] * s[r] * L - (cot[j] * g - x[i] / s[j]) * (cot[q] * g - x[r] / s[q])) / H
    return z, y, o, p


def doubtful(w, z):
    A, B, C, D, R, Q, u, v, k, l, M, F = const(w)
    g = A - B * z
    o = (C - g) / D
    return not (
        z < 1 and o < 1 and z > -1 and o > -1 and R * g - F > 0 and Q * g - k - l > 0
    )


f = gr_real_arb_ctx.new(135)


@cache
def balls(w):
    return tuple(arb(repr(f(y))) for y in domain(w))


# Memoize by exact comparison. The approximate bucket is only for speed.
exact_values = []
buckets = defaultdict(list)


def key(z):
    b = round(float(arb(repr(f(z)))), 8)
    for j in buckets[b]:
        if exact_values[j] == z:
            return j
    j = len(exact_values)
    buckets[b].append(j)
    exact_values.append(z)
    return j


@cache
def exact(w, k):
    q = G.trans(w, exact_values[k])
    return None if q is None else tuple(key(y) for y in q)


def contact(i, z):
    """Walk back through strict transfers, then around the trivalent star."""
    z = key(z)
    while i.pred:
        w, j, i = i.pred
        t = w[j:] + w[:j]
        q = exact(t, z)
        if q is None:
            return False
        z = q[-j]
    h = z
    for w in i.star:
        q = exact(w, z)
        if q is None:
            return False
        z = q[3]
    return exact_values[z] == exact_values[h]


@cache
def invalid(w, i):
    if not doubtful(w, i.z):
        return False
    status["exact"] += 1
    for z, b in zip(domain(w), balls(w)):
        if i.z.overlaps(b) and contact(i, z):
            status["contact"] += 1
            return True
    return False


class Side:
    def __init__(self, z, pred=None):
        self.z = z
        self.pred = pred

    def eq(self, y):
        return self.z.overlaps(y.z)


@lru_cache(125000)
def turn(w, i):
    T = trans4(w, i.z)
    if T is None:
        return None
    return (i, *[Side(z, (w, j, i)) for j, z in enumerate(T[1:], 1)])


@lru_cache(125000)
def gap(a, b, c, i, j, g):
    """Fill a gap by successive sectors, peeling alternately at either side."""
    if g == 0:
        return b == c and i.eq(j)
    for w in use[a, b]:
        d = 360 // w[0]
        if d > g:
            continue
        y = turn(w, i)
        if y is not None and gap(a, c, typ(w[-1]), j, y[-1], g - d):
            return True
    return False


@cache
def area(w):
    return sum(360 // i for i in w) - (len(w) - 2) * 180


class Disk:
    """State of a development, with one cyclic boundary per remaining disk."""

    def __init__(self):
        self.K = []
        self.Z = []
        self.S = []
        self.O = []
        self.pairs = []

    def tile(self, w, z):
        base = len(self.K)
        self.K.extend(w)
        self.Z.extend(z)
        self.S.extend(base + (i + 1) % len(w) for i in range(len(w)))
        self.O.extend([-1] * len(w))
        return [(base + i, 360 // k) for i, k in enumerate(w)]

    def pair(self, d, e):
        assert self.O[d] == self.O[e] == -1 and d != e
        self.O[d], self.O[e] = e, d
        self.pairs.append((d, e))

    def undo(self, q, p):
        while len(self.pairs) > p:
            a, b = self.pairs.pop()
            self.O[a] = self.O[b] = -1
        for v in [self.K, self.Z, self.S, self.O]:
            del v[q:]

    def match(self, d, e):
        K, S, Z = self.K, self.S, self.Z
        return typ(K[d]) == typ(K[S[e]]) and typ(K[e]) == typ(K[S[d]]) and Z[d].eq(Z[e])

    def clean(self, L):
        """Zip all forced full angles and check open star gaps."""
        K, S, Z, O = self.K, self.S, self.Z, self.O
        while L:
            if len(L) < 2:
                return False
            i = next((i for i, (d, q) in enumerate(L) if q >= 360), None)
            if i is None:
                break
            d, q = L[i]
            e, p = L[i - 1]
            if q > 360 or not self.match(e, d):
                return False
            self.pair(e, d)
            if len(L) == 2:
                L.clear()
                return p == 360
            j = (i + 1) % len(L)
            y, t = L[j]
            L[j] = (y, t + p)
            L.pop(i)
            L.pop(i - 1)
        if not L:
            return True
        if len(L) < 3 or 360 + sum(180 - q for d, q in L) < 6:
            return False
        for i, (d, q) in enumerate(L):
            e = L[i - 1][0]
            if not gap(typ(K[d]), typ(K[S[d]]), typ(K[e]), Z[d], Z[e], 360 - q):
                return False
        return True

    def grow(self, P):
        """Attach a new tile or split along a matching exposed side."""
        status["calls"] += 1
        K, S, Z, O = self.K, self.S, self.Z, self.O
        if not P:
            assert min(O) >= 0
            status["out"] += 1
            print(len(K), *[x for i, k in enumerate(K) for x in (k, S[O[i]], O[i])])
            return
        a = min(range(len(P)), key=lambda i: len(P[i]))
        L = P[a]
        rem = P[:a] + P[a + 1 :]
        m = len(L)
        left = 360 + sum(180 - q for d, q in L)
        best = 1e9
        for i, (d, q) in enumerate(L):
            e = L[i - 1][0]
            r, t = L[(i + 1) % m]
            ls = []
            for w in use[typ(K[r]), typ(K[d])]:
                if area(w) > left:
                    continue
                h = 360 - q - 360 // w[1]
                j = 360 - t - 360 // w[0]
                if min(h, j) < 0:
                    continue
                u = turn(w, Z[d])
                if u is None:
                    continue
                if not gap(typ(w[1]), typ(w[2]), typ(K[e]), u[1], Z[e], h):
                    continue
                if not gap(typ(w[0]), typ(w[-1]), typ(K[S[r]]), u[-1], Z[r], j):
                    continue
                if len(w) == 4 and invalid(w, Z[d]):
                    continue
                ls.append((w, u))
            score = 1000 * len(ls) - q - t
            if score < best:
                best = score
                choice = i
                items = ls
        L = L[choice:] + L[:choice]
        d, q = L[0]
        size = len(K)
        p = len(self.pairs)
        for w, y in items:
            (e, g), (a, b), *rest = self.tile(w, y)
            self.pair(d, e)
            u, t = L[1]
            B = [(a, b + q), *rest, (u, t + g)] + L[2:]
            if self.clean(B):
                self.grow(rem + [B] if B else rem )
            self.undo(size, p)
        for j in range(3, m - 2):
            e, r = L[j]
            if not self.match(d, e):
                continue
            self.pair(d, e)
            x = L[1:j]
            y = L[j + 1 :]
            x[0] = (x[0][0], x[0][1] + r)
            y[0] = (y[0][0], y[0][1] + q)
            if self.clean(x) and self.clean(y):
                self.grow(rem + [p for p in (x, y) if p])
            self.undo(size, p)

    def start(self, t, z):
        z.star = t
        patch = []
        for i, w in enumerate(t):
            r = turn(w, z)
            z = r[3]
            p = self.tile(w, r)
            d, q = p[1]
            patch.extend(((d, q + 360 // t[i - 1][3]), p[2]))
        self.pair(3, 4)
        self.pair(7, 8)
        self.pair(11, 0)
        if self.clean(patch):
            status["start"] += 1
            self.grow([patch])


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    stats = Counter()
    for i, t in enumerate(roots(A)):
        stats["root"] += 1
        if not possible(t):
            stats["cut"] += 1
            continue
        z = bracket(t)
        assert star(t) == 1
        invalid.cache_clear()
        turn.cache_clear()
        gap.cache_clear()
        status.clear()
        Disk().start(t, Side(z))
        stats.update(status)
    print(
        "Positive-area quadrilateral words",
        len(set(map(canon, A))),
        len(A),
        "directed",
        file=sys.stderr,
    )
    print(
        "Trivalent stars",
        stats["root"],
        "excluded",
        stats["cut"],
        "retained",
        stats["root"] - stats["cut"],
        file=sys.stderr,
    )
    print(
        "Initial disks",
        stats["start"],
        "visits",
        stats["calls"],
        "closures",
        stats["out"],
        file=sys.stderr,
    )
    print(
        "Boundary tests on attachments",
        stats["exact"],
        "exact contacts",
        stats["contact"],
        file=sys.stderr,
    )


if __name__ == "__main__":
    run()
