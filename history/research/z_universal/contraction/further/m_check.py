from flint import arb as A, ctx

ctx.prec = 80
T = A.pi() / 180
s = lambda x: (x * T).sin()
c = lambda x: (x * T).cos()
b = c(108)
d = s(108)
u = A(0.5)
f = s(60)
Y = ((1 - b) / (2 * f * d)).acos() / T
X = (A(5).sqrt() / 3).acos() / T


class No(Exception):
    pass


def sn(a):
    if a > 1 or a < -1:
        raise No
    if a > -1 and a < 1:
        return (1 - a * a).sqrt()
    return root(1 - a * a)


def root(a):
    if a < 0:
        raise No
    if a > 0:
        return a.sqrt()
    return A(0.5, 0.5) * a.upper().sqrt()


def edge(x, t, y, r, h):
    return (x * y - h) / (t * r)


def H(x, y):
    return b * (u * u - f * f * y) - d * x * u * f * (1 + y) + d * sn(x) * sn(y) * f


def Z(x):
    return u * b - f * d * x


def link(x, y, p=u, t=f, q=u, v=f, r=u, w=f):
    # sides p,u,u,q,r ; asks for folds at first and last outer endpoints, and middle remaining
    # r0=(p,-t*x,t*sinx) r1=(1,0,0) r2=(u,f,0) r3=(a,b_,f*siny)
    a = u * u - f * f * y
    b_ = u * f * (1 + y)
    k = f * sn(y)
    m = t * sn(x)
    h = p * a - t * x * b_ + m * k
    if h < c(168):
        raise No
    den = 1 - h * h
    if den < 0:
        raise No
    if not den > 0:
        raise ValueError
    # r4=(r-q*h)/den r0+(q-r*h)/den r3 + coeff (r3 x r0)
    L = (r - q * h) / den
    M = (q - r * h) / den
    N = -root((v * w) ** 2 - (h - r * q) ** 2) / den
    R1 = r * p + M * (a - p * h) + N * (b_ * m + k * t * x)
    R2 = (
        q * u
        + L * (u * p - f * t * x - u * h)
        + N * (u * (b_ * m + k * t * x) + f * (k * p - a * m))
    )
    return edge(p, t, r, w, R1), edge(u, f, q, v, R2), edge(q, v, r, w, h)


def cross(j, f0):
    # Returns true if possible R, true if resulting v may be high >24.5
    if f0 > 1 or f0 < -1:
        return False, False
    h = H(j, f0)
    z = Z(j)
    if h < -u or h > u + z:
        return False, False
    if h.contains(-u):
        return True, True
    try:
        v, _, _ = link(j, f0, p=b, t=d)
        return True, not (v > c(24.5))
    except No:
        return (h - z).contains(u), False


def test(l, c0):
    # upper H corner with incoming ell (6|3), cyclic 6533
    z = -u * u - f * f * l
    j = edge(b, d, u, f, z)

    def qq(z):
        return -(
            (-u - u * z) * (b - u * z)
            - root(f * f * (1 - z * z) - (-u - u * z) ** 2)
            * root(f * f * (1 - z * z) - (b - u * z) ** 2)
        ) / (f * f * (1 - z * z))

    q = (
        qq(z.lower()).union(qq(z.upper())).union(A(1))
        if l.overlaps(c(X))
        else qq(z.lower()).union(qq(z.upper()))
    )
    # bottom G
    m, dd, e = link(l, c0, r=b, w=d)
    if m < c(15.753) or m > 1 or dd > 1:
        raise No
    # Q star
    f1, _, _ = link(q, c0, r=b, w=d)
    f2, g, _ = link(q, c0, q=b, v=d)
    # D(j), by link diagonal
    zj = Z(j)
    D = -(
        (u - b * zj) * (b - u * zj)
        - root(d * d * (1 - zj * zj) - (u - b * zj) ** 2)
        * root(f * f * (1 - zj * zj) - (b - u * zj) ** 2)
    ) / (f * d * (1 - zj * zj))
    EQ = 1 - 2 * (b - u * zj) ** 2 / (f * f * (1 - zj * zj))
    if g > c(37.377) and H(g, dd) < -u:
        raise No
    yes, high = cross(j, f2)
    if f1.overlaps(D) and (yes or f2.overlaps(EQ)):
        return "D"
    if not yes:
        raise No
    if f2.overlaps(EQ):
        return "E"
    if high:
        return "G"
    raise No


if __name__ == "__main__":
    import sys

    def run(l0, l1, y0, y1, dep):
        try:
            v = test(c(A((l0 + l1) / 2, (l1 - l0) / 2)), c(A((y0 + y1) / 2, (y1 - y0) / 2)))
        except No:
            return 1
        except ValueError:
            v = "den"
        if not dep:
            raise AssertionError((v, l0, l1, y0, y1))
        if l1 - l0 > y1 - y0:
            z = (l1 + l0) / 2
            return run(l0, z, y0, y1, dep - 1) + run(z, l1, y0, y1, dep - 1)
        z = (y1 + y0) / 2
        return run(l0, l1, y0, z, dep - 1) + run(l0, l1, z, y1, dep - 1)

    print(run(30.8984375, 41.8125, 0, 30, 34))


# Convenient strict estimates from the text
def estimates():
    z = -(u * u + f * f * c(X))

    def adj(angle1, angle2, z):
        x = (c(angle1) - c(angle2) * z) / (s(angle2) * root(1 - z * z))
        return x.acos() / T

    y = 180 - adj(120, 60, z) - adj(60, 108, z)
    M = 180 - adj(108, 60, Z(c(y))) - adj(60, 108, Z(c(y)))
    assert y < A("15.753") and M < 80
    assert H(c(A("15.753")), c(A("30.9"))) < -u
    for theta in [0, 80]:
        assert H(c(theta), c(100)) > u + Z(c(theta))
    for r1 in [30, 100]:
        for r2 in [30, 180]:
            x, y1 = c(r1), c(r2)
            assert -A(1) / 8 + 3 * x / 8 - 3 * (1 + x) * y1 / 8 + 3 * s(r1) * s(r2) / 4 > b
    z = -u * u - f * f * c(A("30.8984375"))
    j = edge(b, d, u, f, z)
    q = 180 - adj(120, 60, z) - adj(108, 60, z)
    assert j < c(A("26.1")) and q < 13
    t = 180 - adj(60, 108, Z(c(A("26.1")))) - adj(120, 60, Z(c(A("26.1"))))
    assert t < A("24.5")


if __name__ == "__main__":
    estimates()


def other_estimates():
    z = -u * u - f * f * c(X)

    def adj(angle1, angle2, z):
        x = (c(angle1) - c(angle2) * z) / (s(angle2) * root(1 - z * z))
        return x.acos() / T

    y = 180 - adj(120, 60, z) - adj(60, 108, z)
    M = 180 - adj(108, 60, Z(c(y))) - adj(60, 108, Z(c(y)))
    assert 79 < M

    def pentagon(a, e):
        return b / 4 - d * f * (c(a) + c(e)) / 2 - b * f * f * c(a) * c(e) + f * f * s(a) * s(e)

    for e in [y, Y]:
        assert pentagon(M, e) > u + Z(c(e))
    z = -u * u - f * f * c(30)
    assert 180 - adj(120, 60, z) - adj(108, 60, z) > 13

    def pp(t):
        z = Z(c(t))
        return 2 * ((u - b * z) / (d * root(1 - z * z))).asin() / T

    assert pp(y) > 85
    assert pp(A("26.1")) < A("63.4")
    assert A("63.4") < ((b * b - b) / (d * d)).acos() / T < 64
    z = -u * b - d * f * c(79)
    assert 180 - adj(120, 108, z) - adj(60, 60, z) < 4
    assert (1 - 3 * c(13) - 3 * c(30) - 3 * c(13) * c(30)) / 8 + 3 * s(13) * s(30) / 4 < -u


if __name__ == "__main__":
    other_estimates()
