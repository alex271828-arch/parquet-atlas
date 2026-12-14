"""Verified interval exclusion for the PNPNN branch of the 33333 vertex.
Every argument passed between links is a cosine of an exterior fold.
"""

from m_check import A, T, b, d, u, f, c, H, X, Y, sn, root, Z, No
from E3_check import adjacent
from functools import lru_cache

C = c
c = lru_cache(maxsize=32)(C)


def D0(j):
    zj = Z(j)
    return -(
        (u - b * zj) * (b - u * zj)
        - root(d * d * (1 - zj * zj) - (u - b * zj) ** 2)
        * root(f * f * (1 - zj * zj) - (b - u * zj) ** 2)
    ) / (f * d * (1 - zj * zj))


def D(j):
    return D0(j.lower()).union(D0(j.upper()))


def ac(x):
    if x > 1 or x < -1:
        raise No
    if x > -1 and x < 1:
        return x.acos()
    return A(1.571, 1.571)


def angle(a, sa, v, h):
    return ac((v - a * h) / (sa * sn(h)))


def link(x, y, p=u, t=f, q=u, v=f, r=u, w=f):
    # Sides with cosines p,1/2,1/2,q,r. Given the first two internal
    # folds x,y, combine the angles on either side of the long diagonal.
    z1 = p * u - t * f * x
    z2 = u * u - f * f * y

    def hh(x, y):
        return p * (u * u - f * f * y) - t * x * u * f * (1 + y) + t * sn(x) * sn(y) * f

    h = hh(x, y)
    if h < q * r - v * w or h > q * r + v * w:
        raise No
    end = (q * r - h) / (v * w)

    a1 = angle(p, t, z2, h) + angle(r, w, q, h)
    a2 = angle(u, f, z1, h) + angle(q, v, r, h)
    if a1 > A.pi() or a2 > A.pi():
        raise No
    return -a1.cos(), -a2.cos(), end


def ETO(x):
    if x < c(64) or x > c(37.377):
        raise No
    a = x.acos() / T
    v = adjacent((120, 60, 60, 108), a)
    return C(adjacent((120, 60, 108, 60), v))


def Rlower(e):
    if not e < c(37.378):
        return c(21)
    return ETO(e.upper())


def pg(m, q):
    t = H(m, q)
    return not (t < -u or t > u + Z(m))


def test(r, v):
    # Hinge at the third vertex of J, oriented with the new P on first side
    fi, g, z = link(r, v, r=b, w=d)
    if fi < c(37.378) or z > c(15.752) or z < c(64):
        raise No
    if fi > c(20) or g > 1:
        raise No
    e = D(fi.intersection(c(20).union(c(37.378))))
    if e > c(37.377) or e < c(64):
        raise No
    m, cc, q = link(e, r, p=b, t=d)
    if m < c(15.753) or m > c(8.12) or cc > 1 or cc < c(22) or q < c(61) or q > c(30.9):
        raise No
    e3, p, a = link(v, cc, r=b, w=d)
    if a < c(15.753) or a > c(8.12) or p < c(61) or p > c(30.9) or e3 > c(37.377) or e3 < c(64):
        raise No
    # A trapezoid is impossible if g falls below the least leg fold.
    if g > Rlower(e3):
        if not pg(e3, g):
            raise No
        z3, _, _ = link(e3, g, p=b, t=d)
        if z3 > c(15.752):
            raise No
    # Close the spoke pentagon and test the two outer G links.
    r0, w, s0 = link(q, p)
    if s0 < c(41.811):
        raise No
    if not pg(m, r0) or not pg(a, w):
        raise No
    return "undecided"


def run(x, y, rad, depth):
    try:
        v = test(C(A(x, rad)), C(A(y, rad)))
    except No:
        return 1
    except ValueError:
        v = "numerical"
    if not depth:
        raise ArithmeticError((x, y, rad, v))
    r = rad / 2
    return sum(run(i, j, r, depth - 1) for i in (x - r, x + r) for j in (y - r, y + r))


if __name__ == "__main__":
    assert c(37.378) < C(Y) < c(37.377)
    assert c(41.811) < C(X)
    assert D(c(64)) < c(20)
    for e in [8.12, 16]:
        assert H(c(e), c(61)) > u + Z(c(e))
    print(run(11, 11, 11, 16))
