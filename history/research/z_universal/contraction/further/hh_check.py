"""Interval checks for HHfull.tex.
Requires python-flint. Run with python3.10 hh_check.py.
All trig arguments in degrees. Every interval rejection uses a strict
inequality. The test tt(x,y) retains possible equalities, including
whenever an enclosure overflows the real domain of an inverse function.
"""

from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Run without -O so that checks are enabled.")
ctx.prec = 128
unit = arb.pi() / 180
c = lambda a: (a * unit).cos()
s = lambda a: (a * unit).sin()
b = c(108)
d = s(108)
f = s(60)
a0 = arb(1) / 2
A = lambda v: v.acos() / unit


def angle(a, b, c0):
    return A((c(c0) - c(a) * c(b)) / (s(a) * s(b)))


def quad(w, u):
    """Folds of a four-sided link given the cyclic sides and the first fold."""
    (a1, b1, c1, d1) = w
    D = A(c(a1) * c(b1) - s(a1) * s(b1) * c(u))
    return (
        u,
        180 - angle(b1, D, a1) - angle(c1, D, d1),
        180 - angle(c1, d1, D),
        180 - angle(a1, D, b1) - angle(d1, D, c1),
    )


def hel(k):
    """Folds i,j,k,l of a 6533 link from the third fold k."""
    (u, l, i, j) = quad((60, 60, 120, 108), k)
    return (i, j, u, l)


X = A(arb(5).sqrt() / 3)
Y = A((1 - b) / (2 * d * f))
(x, y) = (quad((120, 60, 108, 60), X)[3], quad((120, 60, 108, 60), X)[1])
H = lambda c1, t: (
    arb(1) / 8 - arb(3) / 8 * (c(c1) + c(t) + c(c1) * c(t)) + arb(3) / 4 * s(t) * s(c1)
)
z = lambda a: b / 2 - d * f * c(a)
d2 = lambda a: arb(1) / 4 - 3 * c(a) / 4


def gc(c1, t):
    """Return the folds p,e,m in the list (p,t,c1,m,e) of G."""
    h = H(c1, t)
    A0 = (1 - h * h).sqrt()
    p = 180 - A((d2(c1) - h / 2) / (f * A0)) - A((a0 - b * h) / (d * A0))
    e = A((b / 2 - h) / (f * d))
    m = 180 - A((d2(t) - h / 2) / (f * A0)) - A((b - h / 2) / (f * A0))
    return (p, e, m)


def dstar(u):
    """The other fold of D, as a function of one fold."""
    return quad((108, 60, 108, 60), u)[1]


def cover(f, *ranges):
    """Verify f on a rectangular domain by bisection. Reject unresolved boxes."""
    global n
    n += 1
    ar = tuple((arb(a).union(arb(b)) for (a, b) in ranges))
    if f(*ar):
        return
    (a, b) = max(ranges, key=lambda e: e[1] - e[0])
    assert b - a > 1e-06, ar
    i = ranges.index((a, b))
    for p in [(a, (a + b) / 2), ((a + b) / 2, b)]:
        cover(f, *ranges[:i], p, *ranges[i + 1 :])


def none(k, q):
    """Test 3. Neither V nor W is a pentagon and the other mixed fold is at least Y."""
    if q > k or H(k, q) < z(y):
        return True
    (i, j, k, l) = hel(k)
    if H(l, q) < z(Y):
        return True
    (p, w, m) = gc(l, q)
    (e0, _, _) = gc(k, q)
    return p < Y and p < 30 and (e0 < 46)


def Wpent(k, q):
    """Test 1. W is a pentagon and V is nonpentagonal."""
    if q > k or H(q, k) < z(y):
        return True
    (p, _, _) = gc(q, k)
    (i, j, _, _) = hel(k)
    return p < dstar(j)


def asym(k, q):
    """Test 4. Test the opposite end of the long base for a mixed configuration."""
    if q > k or H(k, q) < z(y):
        return True
    (i, j, k, l) = hel(k)
    if H(l, q) < z(y):
        return True
    (p, w, m) = gc(l, q)
    (e0, g0, z0) = gc(k, q)
    if z0 < k:
        return True
    if not p.is_finite() or not e0.is_finite():
        return False
    if dstar(p).is_finite() and (not e0.overlaps(dstar(p))):
        return True
    (p1, e1, m1) = gc(m, l)
    return p1 < j


def adjacent(k):
    """Test 2. At k below one degree use 32 < j < 38 to avoid the flat limit."""
    (i, j, k, l) = hel(k)
    if k < 1:
        j = arb(35, 3)
    return quad((108, 60, 120, 60), j)[1] > k and quad((108, 60, 60, 108), j)[1] > k


def h(a, t):
    return b / 4 - d * f * c(a) * (1 + c(t)) / 2 - 3 * b * c(t) / 4 + d * f * s(a) * s(t)


def gab(a, t):
    """Complete a link G from its first two folds a,t. Return the last three."""
    H = h(a, t)
    z0 = (1 - H * H).sqrt()
    half = A((a0 - H / 2) / (f * z0))
    if not half.is_finite() and z0.is_finite() and (z0 > 0):
        v = (a0 - H / 2) / (f * z0)
        if v > 0 and v.lower() < 1:
            half = A(v.lower()).union(arb(0))
    e = 180 - A((d2(t) - H * b) / (d * z0)) - half
    c0 = 180 - A((z(a) - H / 2) / (f * z0)) - half
    dd = 180 - A((H - arb(1) / 4) / (arb(3) / 4))
    return (c0, dd, e)


def Gsym(w):
    """The flanking fold L(w) at the symmetric G corner."""
    H = b / 4 - d * f * c(w) - arb(3) / 4 * b * c(w) ** 2 + arb(3) / 4 * s(w) ** 2
    return (
        180
        - A((a0 - H / 2) / (f * (1 - H * H).sqrt()))
        - A((z(w) - H / 2) / (f * (1 - H * H).sqrt()))
    )


def tt(t, v):
    """Retain equality whenever the intervals overlap or evaluation was inconclusive."""
    return t.overlaps(v) or not (t.is_finite() and v.is_finite())


def W(c0, t):
    return -arb(1) / 8 + arb(3) / 8 * (c(t) - c(c0) - c(c0) * c(t)) + arb(3) / 4 * s(c0) * s(t)


def Gsymz(w):
    """The central fold Z(w) at the symmetric G corner."""
    H = b / 4 - d * f * c(w) - arb(3) / 4 * b * c(w) ** 2 + arb(3) / 4 * s(w) ** 2
    return 180 - A((H - arb(1) / 4) / (arb(3) / 4))


def apex(t, c0):
    """Necessary test at two nonpentagonal sides of a T or Z long base, allowing 33333."""
    if not H(t, c0) < -a0:
        return True
    if not (t < 24.33 or c0 < 24.33) and tt(t, c0):
        return True
    if c0 < 0 or t < 0:
        return False
    if tt(W(t, c0), b) or tt(W(c0, t), b):
        return True
    if H(c0, t) < z(y):
        return False
    if W(c0, t) > b and W(t, c0) > b:
        return False
    return True


def go(f, tol):
    """Check the common domain for k,t, returning any boxes the tests could not exclude."""
    n = 0
    r = []
    stack = [(14.0, 24.333, 14.0, 29.74)]
    while stack:
        (a, b, c, d) = stack.pop()
        n += 1
        if f(arb(a).union(arb(b)), arb(c).union(arb(d))):
            continue
        if max(b - a, d - c) < tol:
            r.append((a, b, c, d))
            continue
        if b - a > d - c:
            t = (a + b) * 0.5
            stack.extend([(a, t, c, d), (t, b, c, d)])
        else:
            t = (c + d) * 0.5
            stack.extend([(a, b, c, t), (a, b, t, d)])
    print(n, len(r))
    if r:
        print([tuple((round(y, 4) for y in (min(x), max(x)))) for x in zip(*r)])
    return r


def okuta(k, t):
    """Exclude U triangular with ordinary apex."""
    if t < k:
        return True
    (i, j, k, l) = hel(k)
    if t > l:
        return True
    (q, e, D) = gc(t, k)
    if q < j or q > Y or e < y or (D < 0):
        return True
    if W(t, k) > b:
        return True
    (s, v, p) = gab(q, l)
    if s < 0 or s > k or v < 0 or (p < y) or (v > 24.332) or (H(v, v) < z(y)):
        return True
    if not tt(gc(v, v)[0], dstar(p)):
        return True
    (C, R, w) = gab(j, t)
    if w > Y or C < 0 or R < 0:
        return True
    if not apex(D, C) and (not tt(t, l)) and (not tt(t, k)):
        return True
    m = gc(v, v)[2]
    if not tt(p, Y) and h(p, m) > a0 + z(p) and (not tt(quad((108, 60, 60, 108), p)[1], m)):
        return True
    return False


def okay(k, t, l, q, e, D):
    """Test the remaining two triangle apexes on one side of a pair of trapezoids."""
    if t < k or t > l:
        return False
    (C, R, w) = gab(hel(k)[1], t)
    if w > Y or w < 24.94 or C < 0 or (R < 0):
        return False
    B = Gsym(w)
    if not apex(D, C):
        return False
    if not tt(w, Y) and (not apex(B, R)):
        return False
    return True


def ll(k, t):
    """Initial tests on both sides of the pair of trapezoids."""
    if t < k:
        return True
    (i, j, k, l) = hel(k)
    if t > l:
        return True
    (q, e, D) = gc(t, k)
    if q < j or q > Y or e < y or (D < 0):
        return True
    if W(t, k) > b:
        return True
    (s, v, p) = gab(q, l)
    if s < 0 or s > k or v < 24.3319 or (p < y) or (v > l):
        return True
    if not okay(k, t, l, q, e, D):
        return True
    (_, ip, jp, kp) = quad((60, 120, 108, 60), v)
    if kp > 24.332 or kp < k or p < jp or (p > Y):
        return True
    (tp, dp, ep) = gab(p, kp)
    if dp < 0 or ep < y:
        return True
    if not okay(kp, tp, v, p, ep, dp):
        return True
    return False


def extra(k, t, l, q, e, D):
    """Match the third edge of J and test the folds at the far end of the B2 pair."""
    (C, R, w) = gab(hel(k)[1], t)
    B = Gsym(w)
    if not (D < x and R < x and (C < x or (C > x and C < 24.33195)) and (e < Y)):
        return True
    if not H(D, C) < -a0:
        return True
    (yP, _, u) = gc(C, D)
    (jP, _, u1) = gc(D, C)
    if tt(w, Y):
        if tt(yP, dstar(e)):
            return True
        if apex(B, R):
            return True
        if not w > 35:
            return True
        if not H(B, R) < z(y):
            return True
        return False
    if not (B < x and w < Y and (w > 25)):
        return True
    if not H(B, R) < -a0:
        return True
    (jP2, _, u2) = gc(B, R)
    if tt(yP, dstar(e)) and tt(u, gc(R, B)[2]):
        return True
    if not tt(jP, jP2):
        return False
    Z = Gsymz(w)
    if tt(Z, u2) and (not Z < 24.33):
        return True
    return not W(Z, u2) > b or not H(Z, u2) < -a0


def ll2(k, t):
    """Finish both sides of the trapezoid pair."""
    if ll(k, t):
        return True
    (i, j, k, l) = hel(k)
    (q, e, D) = gc(t, k)
    if not extra(k, t, l, q, e, D):
        return True
    (s, v, p) = gab(q, l)
    (_, ip, jp, kp) = quad((60, 120, 108, 60), v)
    (tp, dp, ep) = gab(p, kp)
    return not extra(kp, tp, v, p, ep, dp)


def ex(k, t):
    """Exclude U triangular with apex 33333."""
    if t < k:
        return True
    (i, j, k, l) = hel(k)
    if t > l:
        return True
    (q, e, D) = gc(t, k)
    if q < j or q > Y or e < y or (D < 0):
        return True
    if W(t, k) > b:
        return True
    (s, v, p) = gab(q, l)
    if s < 0 or s > k or v < 0 or (p < y) or (H(v, v) < -a0):
        return True
    (C, R, w) = gab(j, t)
    if w > Y or C < 0 or R < 0:
        return True
    return False


def testH(k):
    """Exclude type H at K when U presents its long base."""
    (i, j, k, l) = hel(k)
    (s0, v, p) = gab(j, l)
    if s0 < 0 or v < 24.3319 or p > Y:
        return True
    (_, ip, jp, kp) = quad((60, 120, 108, 60), v)
    if p > jp and h(p, kp) > -a0:
        (tp, dp, ep) = gab(p, kp)
        if tp < kp:
            return True
    if p < 24.95:
        return True
    if p < 25.12:
        return kp < 20
    return not tt(Gsym(p), kp)


if __name__ == "__main__":
    n = 0
    assert hel(arb("24.33195"))[3] > arb("24.33195")
    assert hel(arb("24.332"))[3] < arb("24.332")
    assert hel(1)[1] > 32 and Y < 38
    assert hel(14)[3] > 29.74 and hel(14)[1] < 26
    assert quad((108, 60, 60, 108), 26)[1] > 29.74
    assert dstar(30) > 46
    cover(Wpent, (0, 24.34), (0, 24.34))
    cover(adjacent, (0, 24.34))
    cover(none, (0, 24.34), (0, 24.34))
    cover(asym, (0, 24.34), (0, 24.34))
    cover(lambda a, t: h(a, t) > a0 + z(a), (37.37, 94), (24.33, 41.82))
    print("HHmore and preliminary comparisons:", n, "boxes")
    print("Excluding a triangle across the long base")
    assert not go(okuta, 1e-05)
    n = 0
    print("Testing a second H on the common edge of the triangles")
    cover(testH, (14, 24.333))
    print(n, "boxes")
    print("Testing the two trapezoids")
    assert not go(ll2, 0.005)
    assert H(31, 32) < -a0
    cover(lambda q, t: W(q, t) > b and W(t, q) > b, (32, 94), (21.62, 42))
    print("Exceptional apex on triangle against long base")
    assert not go(ex, 1e-05)
    print("All HH tests passed.")
