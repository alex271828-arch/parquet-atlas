"""All no-pentagon spheres with a triangle, up to maximality.

The source is the angular alphabet alone. Side intervals use FLINT Arb. Every
contact with an endpoint used for rejection has an exact qqbar witness.
"""

import argparse, csv, itertools
from collections import Counter
from flint import arb, ctx
from functools import cache, lru_cache
from pathlib import Path
import sys, time
from collections import defaultdict
from flint.types._gr import gr_real_arb_ctx

J = [3, 4, 5, 6, 8, 10]


def canon(w):
    return min(q[i:] + q[:i] for q in (w, w[::-1]) for i in range(len(w)))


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


def angular(w):
    a = [180 - 360 // i for i in w]
    return 2 * max(a) < sum(a) < 360 and w == canon(w)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--stats", type=Path, help="write per-root counts as CSV")
args = parser.parse_args() if __name__ == "__main__" else parser.parse_args([])
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

allwords = {w for n in (3, 4, 5) for w in itertools.product(J, repeat=n) if angular(w)}
assert len(allwords) == 60
W = {w for w in allwords if len(w) < 5}
# A wall mm has only one possible word on both banks. Both 3 corners
# can be bisected to the common midpoint and that support lowered.
for m in (8, 10):
    assert {w for w in W if w.count(m) > 1} == {(3, m, m)}
    W.remove((3, m, m))

# A strict interior crown is a refinement.
crown = {
    i: (arb(1) / i).cos_pi() / (arb(1) / i).sin_pi() / arb(3).sqrt()
    for i in (3, 4, 5)
}
crown.update({i: cot[i] / arb(3).sqrt() for i in (8, 10)})
diagonal = {
    w for p in (3, 4, 5) if (p, 6, 6) in W
    for w in ((3, p, 3, p), (p, 3, p, 3))
}
roots = sorted(
    (w for w in W if len(w) == 3), key=lambda w: (-sum(360 // j for j in w), w)
)
A = sorted({v for w in W for v in G.syms(w)})
use = defaultdict(list)


def typ(k):
    return 3 if k == 6 else k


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
    """Walk back through strict transfers, to the initial triangle."""
    z = key(z)
    while i.pred:
        w, j, i = i.pred
        t = w[j:] + w[:j]
        q = exact(t, z)
        if q is None:
            return False
        z = q[-j]
    return exact_values[z] == i.qq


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


@cache
def tri(w):
    t = []
    for y in G.tri(w):
        r = Side(arb(repr(f(y))))
        r.qq = y
        r.model = y == G.tri((5, 6, 6))[0]
        t.append(r)
    return tuple(t)


@lru_cache(125000)
def turn(w, i):
    if len(w) == 3:
        t = tri(w)
        return t if i.eq(t[0]) else None
    if w in ((3, 5, 3, 5), (5, 3, 5, 3)) and getattr(i, "model", False):
        return None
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
        self.roots = []
        self.chamber = []

    def tile(self, w, z):
        base = len(self.K)
        if not base:
            self.root = w
        for i in range(len(w)):
            v = w[i:] + w[:i]
            t = (v[1], v[0]) + v[:1:-1]
            sy = tuple(base + (i + h) % len(w) for h in range(len(w)))
            sx = sy[:1] + sy[:0:-1]
            self.chamber.append(((v, sy), (t, sx)))
            if v == self.root:
                self.roots.append((base + i, 0))
            if t == self.root:
                self.roots.append((base + i, 1))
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
        while self.roots and self.roots[-1][0] >= q:
            self.roots.pop()
        for v in [self.K, self.Z, self.S, self.O, self.chamber]:
            del v[q:]

    def match(self, d, e):
        K, S, Z = self.K, self.S, self.Z
        return typ(K[d]) == typ(K[S[e]]) and typ(K[e]) == typ(K[S[d]]) and Z[d].eq(Z[e])

    def uncovered(self, d):
        """No old cyclic star can admit the strict interior crown.
        Inserting optional diagonals changes only grid nodes. A pure
        3-star in this map has no incident optional diagonal.
        """
        a = self.K[d]
        if a == 6:
            return True
        h = d
        while self.K[h] == a and self.Z[h].z < crown[a]:
            assert self.O[h] >= 0
            h = self.S[self.O[h]]
            if h == d:
                status["crowns"] += 1
                return False
        return True

    def prefix(self, d, mirror):
        # Record neighbours in breadth-first order. Backtracking is omitted
        # at each step. The first unknown bank ends the forced prefix.
        C, O = self.chamber, self.O
        a = []
        queue = list(C[d][mirror][1])
        for i, e in enumerate(queue):
            h = O[e]
            if h < 0 or i >= 27:
                break
            w, darts = C[h][mirror]
            a.append(w)
            queue.extend(darts[1:])
        return a

    def canonical(self):
        u = self.prefix(0, 0)
        if not u:
            return True
        for e, rev in self.roots[1:]:
            v = self.prefix(e, rev)
            if v < u[:len(v)]:
                return False
        return True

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
            if not self.uncovered(d):
                return False
            if len(L) == 2:
                L.clear()
                return p == 360 and self.uncovered(e)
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
        if status["calls"] % 5000 == 0:
            print(round(time.time() - t0, 1), status, file=sys.stderr)
        K, S, Z, O = self.K, self.S, self.Z, self.O
        if (not P or len(self.pairs) % 4 == 0) and not self.canonical():
            status["reroot"] += 1
            return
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
                if (
                    w in diagonal
                    and Z[d].eq(tri((max(w), 6, 6))[0])
                    and contact(Z[d], G.tri((max(w), 6, 6))[0])
                ):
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
                self.grow(rem + [B] if B else rem)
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


def main():
    global t0
    print("Angular counts", Counter(map(len, W)), file=sys.stderr)
    columns = ["calls", "reroot", "crowns", "exact", "contact", "out"]
    rows = []
    total = Counter()
    for n, w in enumerate(roots):
        use.clear()
        for v in A:
            if canon(v) not in roots[:n]:
                use[typ(v[0]), typ(v[1])].append(v)
        status.clear()
        invalid.cache_clear()
        turn.cache_clear()
        gap.cache_clear()
        t0 = time.time()
        d = Disk()
        L = d.tile(w, tri(w))
        if d.clean(L):
            d.grow([L])
        print(w, dict(status), "time", time.time() - t0, file=sys.stderr)
        rows.append([w] + [status[k] for k in columns])
        total.update(status)
    print("Total", dict(total), file=sys.stderr)
    if args.stats:
        with args.stats.open("w", newline="") as fp:
            out = csv.writer(fp)
            out.writerow(["root"] + columns)
            out.writerows(rows)


if __name__ == "__main__":
    main()
