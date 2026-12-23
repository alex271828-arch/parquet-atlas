"""Check the two jointly isolated records of Atlas map 4.[69].

Call verify69(table2, table5) with the exact_coordinate_display records.
Every polynomial in d69.json is given in ascending order.
"""

from pathlib import Path
import json
import sympy as sp
from flint import fmpq_poly as P, fmpq as R, fmpz_poly as Z, arb, ctx

(ps, ratio, q) = json.loads(Path(__file__).with_name("d69.json").read_text())
assert Z(ps).degree() == 20 and Z(ps).factor()[1] == [(Z(ps), 1)]
p = P(ps)


def inv(f):
    (g, v, _) = f.xgcd(p)
    assert g == 1
    return v


X = P([0, 1])
Y = P(ratio[0]) * inv(P(ratio[1])) % p
M = R(3, 4)
B = 1 - X * X
L = (1 + X) * R(2, 3)
W = B - M * L**2
U = L * inv(B) % p
V = (W - R(1, 4)) * inv(B * M) % p

# x=26 mod 31 gives a simple root, so the discriminant is nonsquare
# at the corresponding degree-one place of the field.
i = 26
assert int(p(i)) % 31 == 0 and int(p.derivative()(i)) % 31 != 0
d = (R(2, 3) * (1 + i)) ** 2 + 4 * (1 - i * i) * (
    R(3, 4) - i * i - R(1, 3) * (1 + i) ** 2
) / M
assert pow(int(d.p) * pow(int(d.q), -1, 31), 15, 31) == 30


# Elements a+b*s, s=t0/t7 and s^2=U*s+V.
class T:
    def __init__(self, x, y=0):
        self.x = x if isinstance(x, P) else P([x])
        self.y = y if isinstance(y, P) else P([y])

    def __add__(self, o):
        if not isinstance(o, T):
            o = T(o)
        return T(self.x + o.x, self.y + o.y)

    __radd__ = __add__

    def __neg__(self):
        return T(-self.x, -self.y)

    def __sub__(self, o):
        return self + -o

    def __rsub__(self, o):
        return o + -self

    def __mul__(self, o):
        if not isinstance(o, T):
            o = T(o)
        d = self.y * o.y % p
        return T((self.x * o.x + d * V) % p, (self.x * o.y + self.y * o.x + d * U) % p)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, T):
            o = T(o)
        c = T(o.x + o.y * U, -o.y)
        return self * c * inv((o * c).x)

    def __eq__(self, o):
        z = self - o
        return not z.x and (not z.y)


(x, y, l, w, s) = (T(X), T(Y), T(L), T(W), T(0, 1))


def val(i):
    c = q[str(i)]
    return T(-P(c[:20]) / c[-1], -P(c[20:40]) / c[-1])


(f, j, k, n) = map(val, [5, 9, 11, 13])
A = (R(1, 2) - s * l * M) / w
F = (-x / 2 - f * (s - l) * M) / (w * (A - 1))
I = (j * (1 - l) * M - y * (1 + 2 * x) / 2) / w


def norm(r, t):
    return r * r * M + t * t * w


r = R(3, 4) - y - y * y
K = ((M - norm(j, I) - 1 + r) / 2 - k * (1 - j) * M) / (-I * w)
N = ((norm(f, F) - norm(j, I) - 1 + r) / 2 - n * (f - j) * M) / ((F - I) * w)
values = [s, A, x, l, T(1), f, F, T(1), y, j, I, k, K, n, N]


def verify69(table2, table5):
    (a, b) = (t["constants"][0] for t in (table2, table5))
    assert a["equations"] == b["equations"] and len(a["equations"]) == 15
    assert R(a["radius"]) == R(b["radius"]) == R(1, 1000000)
    with ctx.workprec(850):
        _verify(a, b)
    return 40


def _verify(a, b):
    vars = sp.symbols("t0:15")
    for eq in a["equations"]:
        z = T(0)
        for powers, co in sp.Poly(eq, *vars).terms():
            factors = [i for (i, d) in enumerate(powers) for _ in range(d)]
            t = T(R(int(co.p), int(co.q)))
            for i in factors:
                t = t * values[i]
            if factors and factors[0] not in (2, 8):
                assert len(factors) == 2
                t = t * (M if factors[0] in (0, 3, 5, 7, 9, 11, 13) else w)
            z = z + t
        assert z == 0

    def av(f, x):
        y = arb(0)
        for c in reversed(list(f)):
            y = y * x + arb(c)
        return y

    for c in (a, b):
        u = R(c["center"][2])
        lo = u - R(1, 10**6)
        hi = u + R(1, 10**6)
        assert p(lo) * p(hi) < 0
        for _ in range(650):
            t = (lo + hi) / 2
            if p(t) * p(lo) < 0:
                hi = t
            else:
                lo = t
        r = arb(lo, hi - lo)
        for sign in (1, -1):
            s0 = (av(U, r) + sign * (av(U, r) ** 2 + 4 * av(V, r)).sqrt()) / 2
            vs = [
                (av(h.x, r) + s0 * av(h.y, r))
                * (
                    1
                    if i in (2, 8)
                    else arb(M).sqrt()
                    if i in (0, 3, 5, 7, 9, 11, 13)
                    else (-1 if c == a else 1) * av(W, r).sqrt()
                )
                for (i, h) in enumerate(values)
            ]
            if all(
                (abs(x - arb(y)) < arb(R(1, 10**6)) for (x, y) in zip(vs, c["center"]))
            ):
                break
        else:
            assert False
