"""Spherical vertex links. Angles are in units of pi.

Each label k gives a link side of length 1 - 2/k. Folds are cosines
of INTERIOR dihedrals, the negatives of normal-arc cosines. A state lists
the remaining labels after the marked side, starting at the incoming fold.
"""
from fractions import Fraction
from functools import cache
from itertools import product
from collections import defaultdict

from flint import arb, ctx, fmpq
from flint.types._gr import gr_complex_qqbar_ctx, gr_real_arb_ctx, gr_real_qqbar_ctx

REAL = gr_real_qqbar_ctx.new()
_complex = gr_complex_qqbar_ctx.new()
_ball_field = cache(gr_real_arb_ctx.new)


def planar_words():
    # Pryakhin's nineteen mixed words in the order used for the search.
    mixed = [
        (5, 30, 6, 6, 30, 30, 6, 6, 30), (5, 30, 3, 30, 30, 3, 30),
        (3, 30, 30, 6, 6, 30, 5, 30), (3, 30, 5, 5, 5, 30), (6, 6, 30, 5, 5, 5, 30),
        (6,) + (12,) * 10, (6, 6, 12, 12) * 2, (6, 12, 12, 12, 12) * 2,
        (6, 12, 12, 6) + (12,) * 6, (6, 12, 12) * 3,
        (4, 12, 12, 4, 12, 12, 12, 12), (3, 12, 4, 4, 12), (6, 6, 12, 4, 4, 12),
        (4, 12, 12, 4, 12, 6, 12), (3, 12, 12) * 2, (3, 12, 12, 6, 6, 12, 12),
        (3, 6, 6, 6, 6), (3, 3, 6, 6), (3, 6, 3, 6),
    ]
    assert all(sum(60 // k for k in w) == 60 for w in mixed)
    return mixed


def panels(words, bound):
    """All readings of the selected mixed words and every constant up to bound."""
    book = {(k,) * k for k in range(3, bound + 1)}
    for w in words:
        if len(set(w)) > 1:
            for t in (w, w[::-1]):
                book.update(t[i:] + t[:i] for i in range(len(t)))
    return sorted(book)


@cache
def angle(n):
    return Fraction(n - 2, n)


def states(f, limit):
    """Positive defect and strict polygon inequalities on the link."""
    for size in (2, 3, 4):
        room = 2 - angle(f) - (size - 1) * angle(3)
        labels = [k for k in range(3, limit + 1) if angle(k) < room]
        for state in product(labels, repeat=size):
            sides = tuple(map(angle, (f,) + state))
            if 2 * max(sides) < sum(sides) < 2:
                yield state


def ball(x):
    return arb(repr(_ball_field(ctx.prec)(x)))


@cache
def trig_ball(n):
    r = fmpq(n - 2, n)
    return arb.cos_pi_fmpq(r), arb.sin_pi_fmpq(r)


@cache
def trig(n, exact):
    if not exact:
        return trig_ball(n)
    root = _complex(-1) ** (_complex(2) / n)
    return -REAL(root.real), REAL(root.imag)


def sin_from_cos(x):
    # The true value lies in [-1,1] even if an enclosure extends farther.
    d = 1 - x * x
    return d.sqrt() if d > 0 else arb(0).union(d.upper().max(0).sqrt())


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


@cache
def tri_cos(f, adjacent, opposite, exact):
    cf, sf = trig(f, exact)
    ca, sa = trig(adjacent, exact)
    return (trig(opposite, exact)[0] - cf * ca) / (sf * sa)


def quad_constraints(face, state, trig):
    """Pairs (p,q) mean p+q*x > 0 for the incoming fold x.

    The diagonal across the first two sides has cosine t = base + scale*x.
    Both triangles must be strict and the angle sums at both ends below pi.
    """
    ca, sa = trig(face)
    cb, sb = trig(state[0])
    cc, sc = trig(state[-1])
    cd, sd = trig(state[1])
    base, scale = ca * cb, sa * sb
    u, v = ca * sc + cc * sa, cb * sd + cd * sb
    return [
        (1, 1), (1, -1),
        (base - cc * cd + sc * sd, scale),
        (cc * cd + sc * sd - base, -scale),
        (cb * sc + cd * sa - u * base, -u * scale),
        (ca * sd + cc * sb - v * base, -v * scale),
    ]


@cache
def quad_domain(label, state):
    lo, hi = REAL(-1), REAL(1)
    for p, q in quad_constraints(label, state, lambda n: trig(n, True)):
        if REAL.gt(q, 0):
            if REAL.gt(-p / q, lo):
                lo = -p / q
        elif REAL.lt(q, 0):
            if REAL.lt(-p / q, hi):
                hi = -p / q
        else:
            assert REAL.gt(p, 0)
    assert REAL.lt(lo, hi)
    return lo, hi


def _quad_data(f, state, x, y, exact):
    # At the other end of the marked side the outgoing cosine and sine
    # solve ell*X + h*Y = p on the unit circle. Convexity picks ell*Y > h*X.
    a, b, c = state
    cf, sf = trig(f, exact)
    ca, sa = trig(a, exact)
    cc, sc = trig(c, exact)
    t = ca * cf + sa * x * sf
    ell, h = (ca - t * cf) / sf, sa * y
    p = (trig(b, exact)[0] - t * cc) / sc
    norm = ell * ell + h * h
    return ell, h, p, norm, norm - p * p


class Undecided(Exception):
    """The given balls do not decide a strict sign."""


def quad_step(f, state, incoming, exact):
    """Return the outgoing cosine and sine for a strict quadrilateral."""
    def positive(z):
        if exact:
            return REAL.gt(z, 0)
        if not (z > 0 or z <= 0):
            raise Undecided
        return z > 0

    x, y = incoming
    ell, h, p, norm, d = _quad_data(f, state, x, y, exact)
    if not positive(d):
        return None
    g = d.sqrt()
    u, v = (ell * p - h * g) / norm, (h * p + ell * g) / norm
    cf, sf = trig(f, exact)
    cc, sc = trig(state[-1], exact)
    if positive(v) and positive((cc * sf - sc * u * cf) * y - sc * v * x):
        return u, v


def turn(f, s, x):
    """Enclose the outgoing fold. Reject only on a certified contradiction."""
    if len(s) == 2:
        return tri_cos(f, *s[::-1], False) if x.overlaps(tri_cos(f, *s, False)) else None
    if any(a + b * x < 0 for a, b in quad_constraints(f, s, trig_ball)):
        return None
    ell, h, p, norm, d = _quad_data(f, s, x, sin_from_cos(x), False)
    if not norm > 0:
        return arb(0, 1)
    if not d < 0:
        return (ell * p - h * d.nonnegative_part().sqrt()) / norm


def _interval_convex(rays):
    """Require each other ray to lie strictly to the left of every edge."""
    result = True
    n = len(rays)
    for i in range(n):
        normal = cross(rays[i], rays[(i + 1) % n])
        for j in range(2, n):
            det = dot(normal, rays[(i + j) % n])
            if det < 0:
                return False
            if not det > 0:
                result = None
    return result


def middle(f, state, x, y):
    """Enclose the other folds from two known folds at the marked side."""
    a, b = state[0], state[-1]
    if len(state) == 2:
        if x.overlaps(tri_cos(f, a, b, False)) and y.overlaps(tri_cos(f, b, a, False)):
            return (tri_cos(a, b, f, False),)
        return None
    cf, sf = trig_ball(f)
    ca, sa = trig_ball(a)
    cb, sb = trig_ball(b)
    u, v = (1, 0, 0), (cf, sf, 0)
    w = (ca, sa * x, sa * sin_from_cos(x))
    z = (cf * cb + sf * sb * y, sf * cb - cf * sb * y, sb * sin_from_cos(y))
    d = dot(w, z)
    if len(state) == 3:
        if not d.overlaps(trig_ball(state[1])[0]):
            return None
        rays = (u, w, z, v)
    else:
        # The fifth ray has prescribed scalar products with w and z.
        p, q = (trig_ball(i)[0] for i in state[1:3])
        den = 1 - d * d
        if not den > 0:
            return (arb(0, 1),) * 3
        h, k = (p - q * d) / den, (q - p * d) / den
        r = (1 - h * p - k * q) / den
        if r < 0:
            return None
        t = r.nonnegative_part().sqrt()
        mid = tuple(h * i + k * j + t * l for i, j, l in zip(w, z, cross(w, z)))
        rays = (u, w, mid, z, v)
    if _interval_convex(rays[::-1]) is False:
        return None
    return tuple(
        (dot(rays[i], rays[i+2]) - trig_ball(a)[0] * trig_ball(b)[0])
        / (trig_ball(a)[1] * trig_ball(b)[1])
        for i, (a, b) in enumerate(zip(state, state[1:]))
    )


def rim_menu(labels, folds):
    """Complete an open link. Return pairs of (label, cosine) at its ends."""
    def unknown():
        if len(labels) == 2:
            return [((*labels, folds[0]), (*labels[::-1], folds[0]))]
        return [(None, None)]
    budget = 2 - sum(map(angle, labels))
    if budget <= 0:
        return []
    if budget > 1:
        return unknown()
    c, s = trig_ball(labels[0])
    rays = [(arb(1), arb(0), arb(0)), (c, s, arb(0))]
    for label, x in zip(labels[1:], folds):
        p, q = rays[-2:]
        y = sin_from_cos(x)
        a, b = trig_ball(label)
        rays.append(tuple(a * v + b * (x * ((u - c * v) / s) + y * (n / s)) for u, v, n in zip(p, q, cross(p, q))))
        c, s = a, b
    if _interval_convex(rays) is False:
        return []
    u, v = rays[0], rays[-1]
    g = dot(u, v)
    out = []
    # All labels above 60 are constant. One wildcard covers the entire tail.
    if budget > angle(60) and not g > trig_ball(60)[0]:
        out.append(((61, arb(0, 1)), (61, arb(0, 1))))
    if g < trig_ball(60)[0]:
        return out
    if not -1 < g < 1:
        return unknown()
    def end(a, b, p, q):
        ca, sa = trig_ball(a)
        cb, sb = trig_ball(b)
        return b, (dot(p, q) - ca * cb) / (sa * sb)
    def add(a, b, w, z):
        out.append((end(labels[0], a, rays[1], w), end(labels[-1], b, rays[-2], z)))
    for j in range(3, 61):
        if angle(j) >= budget or g > trig_ball(j)[0]:
            break
        if g.overlaps(trig_ball(j)[0]):
            add(j, j, v, u)
    for a, b in product((3, 4, 5), repeat=2):
        if angle(a) + angle(b) >= budget:
            continue
        p, q = trig_ball(a)[0], trig_ball(b)[0]
        h = 1 - g * g
        if not h > 0:
            return unknown()
        mid = tuple(((p - g * q) * i + (q - g * p) * j) / h for i, j in zip(u, v))
        square = (1 - dot(mid, mid)) / h
        if square < 0:
            continue
        k = square.nonnegative_part().sqrt()
        w = tuple(i + k * j for i, j in zip(mid, cross(u, v)))
        if _interval_convex([*rays, w]) is not False:
            add(a, b, w, w)
    return out

def rim_test(book):
    neighbors, corners, edges = defaultdict(set), defaultdict(list), defaultdict(list)
    for w in book:
        neighbors[w[0]].add(w[1])
        corners[w[0]].append(w[1:])
        edges[w[:2]].append(w[:1:-1])
    neighbors[61].add(61)
    def join(arc, l, r):
        if l is None or r is None or len(arc) > 4:
            return True
        if len(l) == 3 or len(r) == 3:  # only two sectors known
            if len(arc) != 2 or len(l) == len(r):
                return True
            (u, v, d), (b, y) = (l, r) if len(l) == 3 else (r, l)
            return b == 61 or any(rim_menu((a, u, v), (y, d)) for a in neighbors[b])
        (a, x), (b, y) = l, r
        if len(arc) == 2:
            return b in neighbors[a] and x.overlaps(y)
        if 61 in (a, b):
            return True
        for i, j in product(neighbors[a], neighbors[b]):
            if len(arc) == 3:
                if rim_menu((i, arc[1], j), (x, y)):
                    return True
            else:
                left = rim_menu((i, arc[1]), (x,))
                right = rim_menu((arc[2], j), (y,))
                if any(join(arc[1:3], c, d) for (_, c), (d, _) in product(left, right)):
                    return True
        return False
    def test(c, q, closed=True):
        # At each rim node list possible arcs outside the marked chambers.
        slots = [] if closed else [([(0, h) for h in neighbors[c[0][0]]], None)]
        for i, s in enumerate(c):
            slots.extend((corners[k], x) for k, x in zip(s[1:-1], q[i]))
            if closed or i + 1 < len(c):
                choices = edges[s[-1], c[(i + 1) % len(c)][0]]
            else:
                choices = [(h, 0) for h in neighbors[s[-1]]]
            slots.append((choices, q[i][-1]))
        n = len(slots)
        anchors = [i for i, (choices, _) in enumerate(slots) if all(len(v) > 1 for v in choices)]
        if len(anchors) < 2:
            return True
        @cache
        def tips(labels, indices):
            return rim_menu(labels, tuple(slots[k % n][1] for k in indices))
        # The tips cache keeps the endpoint objects alive during this test.
        memo = {}
        def match(arc, u, v):
            key = arc, id(u), id(v)
            if key not in memo:
                memo[key] = join(arc, u, v)
            return memo[key]
        rows = []
        if closed:
            anchors.append(anchors[0] + n)
        for a, b in zip(anchors, anchors[1:]):
            row = []
            for arcs in product(*(slots[i % n][0] for i in range(a, b + 1))):
                cuts = [i for i, v in enumerate(arcs) if len(v) > 1]
                ends = []
                for i, j in zip(cuts, cuts[1:]):
                    labels = (arcs[i][-1],) + tuple(v[0] for v in arcs[i + 1 : j + 1])
                    ends.append(tips(labels, range(a + i + 1, a + j + 1)))
                for t in product(*ends):
                    if all(match(arcs[i], u[1], v[0]) for i, u, v in zip(cuts[1:], t, t[1:])):
                        row.append((arcs[0], arcs[-1], t[0][0], t[-1][1]))
            if not row:
                return False
            rows.append(row)
        # Remove every choice with no compatible continuation.
        while True:
            total = sum(map(len, rows))
            for i in range(len(rows) if closed else len(rows) - 1):
                j = (i + 1) % len(rows)
                left, right = set(), set()
                for a, (_, x, _, u) in enumerate(rows[i]):
                    for b, (y, _, v, _) in enumerate(rows[j]):
                        if x == y and (a not in left or b not in right) and match(x, u, v):
                            left.add(a)
                            right.add(b)
                if not left:
                    return False
                rows[i] = [rows[i][k] for k in left]
                rows[j] = [rows[j][k] for k in right]
            if total == sum(map(len, rows)):
                return True
    return neighbors, test

def halves(x):
    return x.lower().union(x.mid()), x.mid().union(x.upper())
