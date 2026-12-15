"""Necessary fold tests on spherical vertex links for labels 3, 4, 5, 6.

The word starts at the marked face. Incoming and outgoing folds are the
interior dihedral angles before and after that side of the link. All ranges
and cells refer to their cosines. A surviving cell is only a possibility.
"""

from functools import cache, cmp_to_key
from itertools import combinations, product
from math import isqrt

DEGREES = {"3": 60, "4": 90, "5": 108, "6": 120}
BINS = 128
DEN = 1 << 65
ZERO, ONE, FREE = (0, 0), (DEN, DEN), (-DEN, DEN)


# Exact ordering of hinge endpoints. All trigonometric arguments are multiples
# of six degrees. Use Q(t), t = 2 cos(6 degrees), with coefficients low first.
# The relation comes from Phi_60(z)/z^8 under t = z + 1/z.
RELATION = (1, 0, -8, 0, 14, 0, -7, 0, 1)
PREC = 1 << 128


def _isolate():
    # t is the largest real conjugate. The polynomial increases on [1.98, 2]
    # (put u = t^2 - 4, giving u^4 + 9u^3 + 26u^2 + 24u + 1).
    def value(m):
        return sum(c * m**i * PREC**(8-i) for i, c in enumerate(RELATION))

    lo, hi = 99 * PREC // 50, 2 * PREC
    if not value(lo) < 0 < value(hi):
        raise ArithmeticError("Bad isolating interval for 2 cos(6 degrees)")
    while hi - lo > 1:
        m = (lo + hi) // 2
        if value(m) < 0:
            lo = m
        else:
            hi = m
    return lo, hi


T = _isolate()


def _minus(p, q):
    return tuple(a - b for a, b in zip(p, q, strict=True))


def _times(p, q):
    r = [0] * 15
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    for i in range(14, 7, -1):
        for j, c in enumerate(RELATION):
            r[i - 8 + j] -= r[i] * c
    return tuple(r[:8])


def _constant(n):
    return (n,) + (0,) * 7


@cache
def _twice_cos(a):
    if a < 0:
        return _twice_cos(-a)
    t = (0, 1) + (0,) * 6
    if a == 0:
        return _constant(2)
    if a == 6:
        return t
    return _minus(_times(t, _twice_cos(a - 6)), _twice_cos(a - 12))


def _sign(p):
    if not any(p):
        return 0
    # Horner evaluation with outward rounding, exploiting 0 < left < right.
    left, right = T
    lo = hi = 0
    for c in reversed(p):
        lo = lo * (right if lo < 0 else left) // PREC + c * PREC
        hi = -(-hi * (right if hi > 0 else left) // PREC) + c * PREC
    if lo <= 0 <= hi:
        raise ArithmeticError("Increase precision to separate algebraic endpoints")
    return 1 if lo > 0 else -1


def _compare(x, y):
    # Every denominator is positive, in particular sin(a) sin(b) > 0.
    return _sign(_minus(_times(x[0], y[1]), _times(y[0], x[1])))


@cache
def _extrema(w):
    """Reduce weak extrema of the marked angle to flattened triangles.

    A strict link of degree > 3 can flex at the marked vertex, its neighbors
    and one more vertex, keeping the intervening chains rigid. At a boundary,
    merge adjacent sides meeting at a straight angle. Repeat until a triangle
    remains or the marked angle is straight or zero. In the latter case two
    monotone chains from the mark have equal length. Endpoints need not be
    attained.
    """
    sides = [DEGREES[k] for k in w]
    perimeter = sum(sides)
    candidates = []
    if 2 * (sides[0] + sides[-1]) <= perimeter:
        candidates.append((_constant(-1), _constant(1)))
    if any(2 * sum(sides[:i]) == perimeter for i in range(1, len(w))):
        candidates.append((_constant(1), _constant(1)))
    for i, j in combinations(range(1, len(w)), 2):
        a, c, b = sum(sides[:i]), sum(sides[i:j]), sum(sides[j:])
        if 2 * max(a, b, c) < perimeter:
            # Spherical cosine law, using products expressed as sums.
            p, q = _twice_cos(a - b), _twice_cos(a + b)
            numerator = _minus(_minus(_times(_constant(2), _twice_cos(c)), p), q)
            candidates.append((numerator, _minus(p, q)))
    key = cmp_to_key(_compare)
    return min(candidates, key=key), max(candidates, key=key)


@cache
def _dyadic(x):
    # Bracket the exact quotient in adjacent multiples of 1/DEN.
    p, q = x
    lo, hi = -DEN, DEN
    while lo <= hi:
        m = (lo + hi) // 2
        s = _sign(tuple(DEN * a - m * b for a, b in zip(p, q)))
        if s == 0:
            return m, m
        if s < 0:
            hi = m - 1
        else:
            lo = m + 1
    return hi, lo


def link_words():
    # Positive defect bounds the degree by five. Strict convexity of the
    # spherical link bounds its longest side by the sum of the others.
    for degree in range(3, 6):
        for labels in product(DEGREES, repeat=degree):
            sides = [DEGREES[k] for k in labels]
            if 2 * max(sides) < sum(sides) < 360:
                yield "".join(labels)


@cache
def _ranks():
    bounds = {s: _extrema(s) for s in link_words()}
    rank, prev, ranks = 0, None, {}
    for x in sorted(set(x for pair in bounds.values() for x in pair), key=cmp_to_key(_compare)):
        if prev is not None and _compare(prev, x):
            rank += 2
        prev, ranks[x] = x, rank
    return {w: (ranks[a] + (len(w) > 3), ranks[b] - (len(w) > 3))
            for w, (a, b) in bounds.items()}


def hinge_rank(w):
    """Comparable integer ranks, excluding both endpoints at flexible links."""
    return _ranks()[w]


@cache
def hinge_bound(w):
    """Outward enclosure of the incoming cosine, in units of 1/DEN."""
    a, b = _extrema(w)
    return _dyadic(a)[0], _dyadic(b)[1]


# Closed dyadic intervals. Floor lower bounds and round upper bounds up.
def _meet(a, b):
    return max(a[0], b[0]), min(a[1], b[1])


def _add(a, b):
    return a[0] + b[0], a[1] + b[1]


def _sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def _mul(a, b):
    p = [x * y for x in a for y in b]
    return min(p) // DEN, -(-max(p) // DEN)


def _div(a, b):
    if b[0] <= 0:
        raise ArithmeticError("Interval divisor must be positive")
    return (min(x * DEN // y for x in a for y in b),
            max(-(-x * DEN // y) for x in a for y in b))


def _square(a):
    lo, hi = sorted((a[0]**2, a[1]**2))
    return (0 if a[0] <= 0 <= a[1] else lo // DEN), -(-hi // DEN)


def _root(a):
    return isqrt(max(0, a[0]) * DEN), isqrt(a[1] * DEN) + 1


@cache
def _trig(k):
    a = DEGREES[k]
    return tuple(_dyadic((_twice_cos(d), _constant(2))) for d in (a, 90-a))


@cache
def _advance(w, x):
    """Project a quadrilateral across its diagonal to bound the next fold."""
    out = hinge_bound(w[1:] + w[:1])
    if len(w) != 4:
        return out
    (ca, sa), (cc, sc), (cd, _), (cb, sb) = map(_trig, w)
    g = _meet(FREE, _add(_mul(ca, cb), _mul(_mul(sa, sb), x)))
    delta = _sub(ONE, _square(g))
    if g[0] > g[1] or delta[1] <= 0:
        return (1, 0)
    if delta[0] <= 0:
        return out
    # The two remaining rays are on opposite sides of the diagonal plane.
    p, q = _sub(cb, _mul(ca, g)), _sub(cd, _mul(cc, g))
    h = _sub(_mul(delta, _sub(ONE, _square(ca))), _square(p))
    k = _sub(_mul(delta, _sub(ONE, _square(cc))), _square(q))
    if min(h[1], k[1]) <= 0:
        return (1, 0)
    area = _root(_mul((max(0, h[0]), h[1]), (max(0, k[0]), k[1])))
    den = _mul(delta, _mul(sa, sc))
    return _meet(out, _div(_sub(_mul(p, q), area), den)) if den[0] > 0 else out


def _dot(a, b):
    x, y, z = map(_mul, a, b)
    return _add(x, _add(y, z))


def _cross(a, b):
    return tuple(_sub(_mul(a[i-2], b[i-1]), _mul(a[i-1], b[i-2])) for i in range(3))


def _convex(rays):
    for i, u in enumerate(rays):
        n = _cross(u, rays[(i+1) % len(rays)])
        for j, v in enumerate(rays):
            if (j-i) % len(rays) > 1 and _dot(n, v)[1] <= 0:
                return False
    return True


def _five(w, incoming, outgoing):
    """Reconstruct x,u,v,y,m on the sphere. The marked side is uv."""
    (c, s), (cr, sr), (r, _), (l, _), (cl, sl) = map(_trig, w)
    u, v = (ONE, ZERO, ZERO), (c, s, ZERO)
    x = (cl, _mul(sl, incoming), _mul(sl, _root(_sub(ONE, _square(incoming)))))
    y = (_add(_mul(cr, c), _mul(_mul(sr, s), outgoing)),
         _sub(_mul(cr, s), _mul(_mul(sr, c), outgoing)),
         _mul(sr, _root(_sub(ONE, _square(outgoing)))))
    if not _convex((x, u, v, y)):
        return False
    g = _meet(FREE, _dot(x, y))
    det = _sub(ONE, _square(g))
    if det[1] <= 0:
        return False
    if det[0] <= 0:
        return True
    # Solve x.m = l and y.m = r. The positive height along x cross y puts
    # m on the opposite side of the diagonal from the marked side.
    a, b = _div(_sub(l, _mul(g, r)), det), _div(_sub(r, _mul(g, l)), det)
    num = _sub(ONE, _add(_mul(a, l), _mul(b, r)))
    if num[1] <= 0:
        return False
    h = _root(_div((max(0, num[0]), num[1]), det))
    m = tuple(_add(_add(_mul(a, i), _mul(b, j)), _mul(h, k))
              for i, j, k in zip(x, y, _cross(x, y)))
    return _convex((x, u, v, y, m))


@cache
def fold_table(w):
    """For each incoming cell return the bit mask of possible outgoing cells.

    Cells are closed, so a point on a boundary belongs to both neighbors.
    Test both directions, keeping any case left uncertain by a division.
    """
    cells = [(-DEN + i * (2*DEN // BINS), -DEN + (i+1) * (2*DEN // BINS))
             for i in range(BINS)]
    reverse = w[:1] + w[:0:-1]
    rows = []
    for cell in cells:
        x = _meet(cell, hinge_bound(w))
        mask = 0
        if x[0] <= x[1]:
            out = _advance(w, x)
            for j, other in enumerate(cells):
                y = _meet(other, out)
                if y[0] > y[1]:
                    continue
                possible = _meet(x, _advance(reverse, y))
                if possible[0] <= possible[1] and (len(w) < 5 or _five(w, possible, y)):
                    mask |= 1 << j
        rows.append(mask)
    return tuple(rows)
