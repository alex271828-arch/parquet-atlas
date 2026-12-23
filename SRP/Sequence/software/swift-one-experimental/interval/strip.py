"""Propose roots in a square strip. Verify all chords before isolation."""

from flint import fmpq_poly as P, fmpq as Q, arb, ctx
from geo_lib.algebraic import A, arb_of
from geo_lib.field import evaluate
import roots
import re


def inv(a, mod):
    g, t, _ = a.xgcd(mod)
    if not g.is_one():
        raise ZeroDivisionError
    return t % mod


def mul(a, b, U, m):
    x, y = a
    u, v = b
    return ((x * u + y * v * U) % m, (x * v + y * u) % m)


def sub(a, b):
    return a[0] - b[0], a[1] - b[1]


class Model:
    """Coordinates (x,y,z sqrt(Z)) in Q[d][sqrt(U)], positive roots."""

    def __init__(self, d, m, U, Z):
        self.d, self.m, self.U, self.Z = d, m, U, Z
        self.cache = {}
        self.b = arb_of(d, 512)

    def ball(self, p):
        ans = arb(0)
        for v in reversed(p.coeffs()):
            ans = ans * self.b + v
        return ans

    def value(self, ab, weight=None):
        a, b = ab
        w = weight if weight is not None else P([1])
        key = tuple(a), tuple(b), tuple(w)
        if key not in self.cache:

            def root(p, s):
                if not p:
                    return A(0)
                if s == 1:
                    return evaluate(self.d, p)
                q = evaluate(self.d, (p * p * s) % self.m).sqrt()
                sign = self.ball(p)
                return q if sign > 0 or (not sign < 0 and evaluate(self.d, p).sign() > 0) else -q

            if a and b and self.U:
                import scalar_root

                self.cache[key] = scalar_root.value(self, a, b, w)
            else:
                self.cache[key] = root(a, w) + root(b, (w * self.U) % self.m)
        return self.cache[key]

    def distance(self, i, j):
        a = b = P()
        for u, v, w in zip(self.rows[i], self.rows[j], (1, 1, self.Z)):
            x, y = sub(u, v)
            a = a + w * (x * x + self.U * y * y)
            b = b + 2 * w * x * y
        return self.value((a % self.m, b % self.m))

    def orient(self, a, b, c, d):
        def vector(i):
            return [sub(x, y) for x, y in zip(self.rows[i], self.rows[a])]

        def product(x, y):
            return mul(x, y, self.U, self.m)

        u, v, w = map(vector, (b, c, d))
        f = g = P()
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            x, y = product(u[i], sub(product(v[j], w[k]), product(v[k], w[j])))
            f = f + x
            g = g + y
        return self.value((f % self.m, g % self.m)).sign()


def shapes(d):
    # A=(0,0,0), B=(0,1,0). The triangle tip is D=(d,1/2,z),
    # z²=Z. The wing points are (0,1/2±h,z v). The next tip is
    # K=(g,1/2,z(v+W)). Eliminate g² between two necessary equations
    # from fold_square.py. A zero divisor gives no proposal.
    digits = re.fullmatch(r"PolynomialRootIndexed\(List\(([-0-9, ]+)\), *[0-9]+\)", d.text())
    if not digits:
        return
    m = P([int(s) for s in digits[1].split(",")])
    if m.degree() != d.degree() or evaluate(d, m):
        return
    x = P([0, 1])
    half = P([Q(1, 2)])
    Z = (3 * half / 2 - x * x) % m
    if evaluate(d, Z).sign() <= 0:
        return
    v = inv(1 - x * x, m)
    h = ((3 * x * x - 2) * v / 2) % m
    b = (h * h) % m
    r = 1 - b
    a0, a1, a2 = 4 * r, -4 * x * (2 * r - 1), 4 * r * (x * x - 1) + 1
    for q in (0, 1, -1):
        if q:
            j = 2 * q * h
            c0, c1, c2 = 4 * b - 3 - 2 * j, 2 + j - 4 * b, 1 + j - 3 * b
        else:
            c0, c1, c2 = 4 * b - 1, -4 * b, 1 - 3 * b
        try:
            g = ((a0 * c2 - c0 * a2) * inv(c0 * a1 - a0 * c1, m)) % m
            if (a0 * g * g + a1 * g + a2) % m or (c0 * g * g + c1 * g + c2) % m:
                continue
            W = ((r - half - x * g) * inv(Z * (1 - v), m)) % m
            beta = inv(2 * Z * W, m)
            plus = inv(2 * (1 + g), m)
            # The last two points have first coordinate 1/2.
            # Equal signs give opposite offsets h(1+2g)/(2+2g)
            # from a shared quadratic term. Opposite signs give ±1/2.
            U = P() if q else ((1 + 2 * g) * (r - g * g) * inv(2 * (1 - g) * (1 + g) ** 2, m)) % m
        except ZeroDivisionError:
            continue
        if evaluate(d, U).sign() < 0:
            continue
        for z in (-1, 1):
            for direction in (-1, 1):
                model = Model(d, m, U, Z)

                def scalar(a):
                    return (a if isinstance(a, P) else P([a]), P())

                rows = [(scalar(i), scalar(j), scalar(0)) for i in (0, 1) for j in (0, 1)]
                for i in (0, 1):
                    for s in (-1, 1):
                        rows.append((scalar(i), scalar(half + s * h), scalar(z * v)))
                for u, t in ((x, P([1])), (g, (v + W) % m)):
                    for i in (u, 1 - u):
                        rows.append((scalar(i), scalar(half), scalar(z * t)))
                for s in (-1, 1):
                    y = s * direction * half if q else (s * h * (1 + 2 * g) * plus) % m
                    j = P() if q else P([direction])
                    t = (v + beta * (1 - g + 2 * s * h * (y - s * h))) % m
                    k = (beta * 2 * s * h * j) % m
                    rows.append((scalar(half), (half + y, j), (z * t, z * k)))
                yield model, rows


def proposal(iso, x):
    if len(iso.fixed) != 4 or iso.size != 14:
        return None
    data = [
        tuple(arb_of(t) for t in iso.fixed[v])
        if v in iso.fixed
        else x[iso.index[v] : iso.index[v] + 3]
        for v in range(iso.size)
    ]
    for swap in (False, True):
        for i in iso.free:
            a, b, z = data[i]
            if swap:
                a, b = b, a
            if not b.contains(arb(1) / 2) or not (a * a + z * z).contains(arb(3) / 4):
                continue
            d = roots._propose(a, 20, 110)
            if d is None:
                continue
            with ctx.workprec(768):
                for model, rows in shapes(d):
                    if swap:
                        rows = [(b, a, c) for a, b, c in rows]
                    h = model.ball(model.Z).sqrt()
                    r = model.ball(model.U).sqrt()

                    def hint(row):
                        return [
                            float((model.ball(a) + model.ball(b) * r) * s)
                            for (a, b), s in zip(row, (1, 1, h))
                        ]

                    coords = list(map(hint, rows))
                    assignment = []
                    for point in data:
                        xyz = [float(t.mid()) for t in point]
                        dist = [sum((v - w) ** 2 for v, w in zip(xyz, y)) for y in coords]
                        if min(dist) > 1e-12:
                            break
                        assignment.append(dist.index(min(dist)))
                    if len(set(assignment)) != iso.size:
                        continue
                    model.rows = [rows[k] for k in assignment]
                    if not all(model.distance(i, j) == q for i, j, q in iso.chords):
                        continue
                    points = [
                        tuple(model.value(c, w) for c, w in zip(row, (None, None, model.Z)))
                        for row in model.rows
                    ]
                    if any(points[v] != p for v, p in iso.fixed.items()):
                        continue
                    if any(points[i] == points[j] for i in range(iso.size) for j in range(i)):
                        continue
                    iso.fields[id(points)] = (points, model)
                    return points
    return None
