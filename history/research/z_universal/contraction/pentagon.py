"""Strict spherical-link test. All roots come from the angle words.
X = sin(a) sin(d) cos(interior dihedral) on the edge at sectors d,a.
All sin products on an edge are the same at the two endpoints.
The mesh nodes are in Q(t), t=sin(60)sin(108), with t^4=15t^2/16-45/256.
"""

from functools import lru_cache
from itertools import product
from flint import arb, ctx, fmpq_poly, fmpq

ctx.prec = 160
K = fmpq_poly
t = K([0, 1])
M = t**4 - 15 * t * t / 16 + fmpq(45, 256)
tau = (3 * (5 + arb(5).sqrt()) / 32).sqrt()
powers = [tau**i for i in range(4)]


def real(a):
    return sum((x * y for x, y in zip(a.coeffs(), powers)), arb(0))


def sign(a):
    if not a:
        return 0
    v = real(a)
    if v > 0:
        return 1
    if v < 0:
        return -1
    raise ArithmeticError("increase interval precision")


def inverse(a):
    g, v, _ = a.xgcd(M)
    assert g == 1
    return v


V, P, U = 60, 108, 120
C = {P: (6 - 32 * t * t / 3) / 4, V: K([1]) / 2, U: K([-1]) / 2}
S = {P: 4 * t / 3, V: K([1]), U: K([1])}  # sine divided by sin(60)


def mul(a, b):
    return a * b % M


def rot(a, j):
    return a[j:] + a[:j]


def rev(v):
    return v[:1] + v[:0:-1]


def domain(v):
    a, b, c = map(C.get, v[:3])
    if len(v) == 3:
        x = b - mul(a, c)
        return x, x
    d = C[v[3]]
    A, B, F, D = map(S.get, v)
    # Two spherical triangles across the diagonal of cosine z.
    # For each end of that diagonal the two base angles must sum to < pi.
    l, h = mul(a, d) - mul(A, D) * 3 / 4, mul(a, d) + mul(A, D) * 3 / 4

    def restrict(p, q):
        nonlocal l, h
        # p-q*z>0
        if not q:
            assert sign(p) > 0
            return
        z = mul(p, inverse(q))
        if sign(q) > 0:
            if sign(z - h) < 0:
                h = z
        elif sign(z - l) > 0:
            l = z

    restrict(mul(b, c) + mul(B, F) * 3 / 4, K([1]))
    restrict(-mul(b, c) + mul(B, F) * 3 / 4, K([-1]))
    restrict(mul(d, B) + mul(c, A), mul(a, B) + mul(b, A))
    restrict(mul(a, F) + mul(b, D), mul(d, F) + mul(c, D))
    assert sign(h - l) > 0
    return l - mul(a, d), h - mul(a, d)


def full(w):
    return tuple(rot(w, i) for i in range(len(w)))


def ordinary(s):
    return P in s and 360 - sum(s) == 12 * s.count(P)


def allowed(s):
    return ordinary(s) or tuple(sorted(s)) in [(V, P, U), (V, V, V, P)]


words = sorted(w for n in [3, 4] for w in product([V, P, U], repeat=n) if allowed(w))
bounds = {w: domain(w) for w in words}


def oppose(w, x):
    a, b, c, d = map(C.get, w)
    return x + mul(a, d) - mul(b, c)


def grid(n):
    global cuts, index, limits
    vals = [x for w in words for x in bounds[w]]
    vals += [K([j]) / n for j in range(-n, n + 1)]
    vals.sort(key=lambda x: float(real(x)))
    cuts = []
    for x in vals:
        if not cuts or x != cuts[-1]:
            if cuts:
                assert sign(x - cuts[-1]) > 0
            cuts.append(x)
    index = {str(x): i * 2 for i, x in enumerate(cuts)}
    limits = {}
    for w, (l, h) in bounds.items():
        if len(w) == 4:
            assert (oppose(w, l), oppose(w, h)) == bounds[rot(w, 2)]
        limits[w] = index[str(l)] + (l != h), index[str(h)] - (l != h)
    transfer.cache_clear()


def locate(v):  # comparisons of desired number with cut
    a, b = 0, len(cuts) - 1
    while a <= b:
        j = (a + b) // 2
        s = v(cuts[j])
        if not s:
            return 2 * j
        if s < 0:
            b = j - 1
        else:
            a = j + 1
    assert 0 < a < len(cuts)
    return 2 * a - 1


@lru_cache(None)
def transfer(w, i, opposite=False):
    # At a true domain endpoint use the continuous monotone limit.
    x = cuts[i]
    l, h = bounds[w]
    if opposite:
        y = oppose(w, x)
        return locate(lambda q: sign(y - q))
    if x == l:
        return index[str(bounds[rot(w, 1)][1])]
    if x == h:
        return index[str(bounds[rot(w, 1)][0])]
    a, b, c, d = map(C.get, w)
    z = mul(a, d) + x
    den = 1 - mul(z, z)
    assert sign(den) > 0

    def det(a, b):
        return den - mul(a, a) - mul(b, b) + 2 * mul(z, mul(a, b))

    rad = mul(det(a, d), det(b, c))
    assert sign(rad) > 0
    k = mul(a, b) + mul(c, d) - mul(z, mul(a, c) + mul(d, b)) - mul(den, mul(a, b))

    # Adjacent output is (k-sqrt(rad))/den.
    def compare(q):
        diff = k - mul(q, den)
        if sign(diff) <= 0:
            return -1
        return sign(mul(diff, diff) - rad)

    return locate(compare)


def image(w, ab, opposite=False):
    if len(w) == 3:
        return limits[rot(w, 1)]
    i, j = ab
    left = transfer(w, i // 2, opposite)
    right = transfer(w, (j + 1) // 2, opposite)
    if opposite:
        return left + (i % 2 and not left % 2), right - (j % 2 and not right % 2)
    return right + (j % 2 and not right % 2), left - (i % 2 and not left % 2)


def intersect(a, b):
    return max(a[0], b[0]), min(a[1], b[1])


def meet(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def solve(w):
    intervals = [intersect(limits[v], limits[rev(w[j - 1])]) for j, v in enumerate(w)]
    if any(i > j for i, j in intervals):
        return

    def reduce(row):
        while True:
            prev = row.copy()
            for i in (0, 1, 2, 3, 4, 4, 3, 2, 1, 0):
                j = (i + 1) % 5
                row[j] = intersect(row[j], image(w[i], row[i]))
                if row[j][0] > row[j][1]:
                    return
                row[i] = intersect(row[i], image(rev(w[i]), row[j]))
                if row[i][0] > row[i][1]:
                    return
            if row == prev:
                break
        a, b = row[0]
        if a < b:
            m = (a + b) // 2
            yield from reduce([(a, m)] + row[1:])
            yield from reduce([(m + 1, b)] + row[1:])
        else:
            data = []
            for j, v in enumerate(w):
                x, y = row[j], row[(j + 1) % 5]
                if len(v) == 3:
                    d = (x, y, limits[rot(v, 2)])
                else:
                    d = (x, y, image(v, x, True), image(rot(v, 1), y, True))
                data.append((v, d))
            yield tuple(data)

    yield from reduce(intervals)


FACES = ((P,) * 5, (V,) * 3, (V, U, V, U), (V, V, U, U))
sides = {pair for f in FACES for pair in zip(f, rot(f, 1))}


def rings(covered_exception=False):
    def visit(w):
        if len(w) == 5:
            if (w[-1][1], w[0][-1]) in sides and min(full(w)) == w:
                yield w
            return
        for v in words:
            if not ordinary(v) and (not covered_exception or any(not ordinary(q) for q in w)):
                continue
            if v[0] == P and (not w or (w[-1][1], v[-1]) in sides):
                yield from visit(w + (v,))

    yield from visit(())
