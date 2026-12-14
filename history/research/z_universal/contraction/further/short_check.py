"""Trig bounds for the short-base lemma. All angles are in degrees."""

from flint import ctx, arb

ctx.prec = 160
unit = arb.pi() / 180
c = lambda x: (x * unit).cos()
s = lambda x: (x * unit).sin()
ang = lambda t: t.acos() / unit


def ad(x, y, z):
    return ang((c(z) - c(x) * c(y)) / (s(x) * s(y)))


p, d, u = c(108), s(108), s(60)
Y = ang((1 - p) / (2 * d * u))
x = 180 - 2 * ad(60, 144, 108)
y = Y - x


def transfer(w, t):
    a, b, e, f = [{3: 60, 5: 108, 6: 120}[int(j)] for j in w]
    D = ang(c(a) * c(f) - s(a) * s(f) * c(t))
    return (
        t,
        180 - ad(a, D, f) - ad(b, D, e),
        180 - ad(b, e, D),
        180 - ad(f, D, a) - ad(e, D, b),
    )


def z(t):
    return p / 2 - d * u * c(t)


def J(a, e):
    return p / 4 - d * u * (c(a) + c(e)) / 2 - 3 * p * c(a) * c(e) / 4 + 3 * s(a) * s(e) / 4


def h(a, b):
    return p * (1 - 3 * c(b)) / 4 - d * u * c(a) * (1 + c(b)) / 2 + d * u * s(a) * s(b)


def cover(fun, lo, hi):
    t = arb(lo).union(arb(hi))
    if fun(t):
        return
    if hi - lo < 1e-7:
        raise ValueError(fun, t)
    m = (lo + hi) / 2
    cover(fun, lo, m)
    cover(fun, m, hi)


def D(t):
    return transfer("5353", t)[1]


def G3(t):
    return transfer("5363", t)[3]


def r(t):
    return transfer("5336", t)[3]


def f(t):
    return transfer("6353", t)[3]


def q(t):
    return transfer("6533", t)[3]


def a(t):
    return transfer("6533", t)[2]


def phi(t):
    return transfer("6353", t)[1]


def E(t):
    return transfer("5533", t)[3]


R = arb(29733) / 1000
assert phi(R) > R and phi(R + 0.001) < R + 0.001
assert f(R + 0.001) > 24 and f(R) < 25
assert D(48.3) > 28
assert r(40) > R + 0.001
assert transfer("5633", y)[1] < 48.3 and 30 < transfer("5633", y)[3] < 31
# If p >=44.6 then f(g)>32, q>24.3 and 3|6 would be too large
g = r(44.6)
assert q(g) > g


# D opposite G at final corner, other mixed fold must be smaller than y
def remote(t):
    g = r(t)
    k = phi(g)
    b = q(k)
    if not (0 < b < 15 and b < E(t)):
        return False
    # e is found from h(t,b), diagonal from the P ray to the fourth ray.
    H = h(t, b)
    # from e to r3 (other side across the diagonal)
    # e=180-ad(60,dist,60)-ad(108,dist,acos(.25-.75cos b))
    e = (
        180
        - ad(60, ang(H), 60)
        - ang((arb(1) / 4 - 3 * c(b) / 4 - p * H) / (d * (1 - H * H).sqrt()))
    )
    return e < y


cover(remote, 40, 44.6)


# If q<=10 at a G with b=c=q, use c=q to find e explicitly
def large(q):
    a = D(transfer("3653", q)[3])
    return J(a, y) > (1 - 3 * c(q)) / 4 and J(a, 94) > (1 - 3 * c(q)) / 4


# angular expression singular at q=0. rewrite via sine law.
def low(q):
    H = (1 - 3 * c(q)) / 4
    # psi is angle(60,t,60) where cos(t)=H
    # cos(psi)*u*sin(t)=(1-H)/2
    # sin(psi)*u*sin(t)=sqrt((1-H)(1+2H)/2)=1.5*cos(q/2)*sin(q/2)
    ze = H / 2 - c(q) * (1 - H) / 2 + 3 * s(q) * s(q) / 4
    return ze < z(y)


cover(low, 0, 10)
cover(large, 10, 31)


def W(t, v):
    return (-1 + 3 * (c(v) - c(t) - c(v) * c(t)) + 6 * s(t) * s(v)) / 8


assert W(x, 94) > p and W(42, 94) > p
assert (1 - 3 * (2 * c(31) + c(31) ** 2) + 6 * s(31) ** 2) / 8 < -arb(1) / 2
print("Checked the short-base inequalities.")
