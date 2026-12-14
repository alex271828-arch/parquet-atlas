"""Rule out two H endpoints on a short base with both bases on pentagons.

All link functions consume and produce cosines. A failed necessary
condition raises No. An undecided branch forces further subdivision.
"""

from m_check import A, No, Z, H, root, sn, b, d, u, f, Y, X, c, edge

CY = c(Y)
CX = c(X)
cy = c(A("15.752"))
cx = c(A("21.624"))


def n(v, lim=A(1)):
    # All folds passed here are acute by the bounds in the note.
    if v > lim or v < 0:
        raise No
    return v


def eQ(x):
    z = Z(x)
    return 1 - 2 * (b - u * z) ** 2 / (f * f * (1 - z * z))


def D(x):
    z = Z(x)
    return -(
        (u - b * z) * (b - u * z)
        - root(d * d * (1 - z * z) - (u - b * z) ** 2)
        * root(f * f * (1 - z * z) - (b - u * z) ** 2)
    ) / (f * d * (1 - z * z))


def J(x, y):
    return b / 4 - d * f * (x + y) / 2 - 3 * b * x * y / 4 + 3 * sn(x) * sn(y) / 4


def Ha(x, y):
    return A(1) / 8 - 3 * (x + y + x * y) / 8 + 3 * sn(x) * sn(y) / 4


def cl(v):
    if v < 0:
        raise No
    if not v > 0:
        return A(0.5, 0.5) * v.upper().sqrt()
    return v.sqrt()


def sf(a, w, den):
    # cos (pi - acos(a/sqrt(den))-acos(w/sqrt(den)))
    if a + w < 0:
        raise No
    r1 = cl(den - a * a)
    r2 = cl(den - w * w)
    z = (r1 * r2 - a * w) / den
    if z > A(0.5):
        t = (a * r2 + w * r1) / den
        return cl(1 - t * t)
    return z


def G(x, y):
    # list x, y, l, r, z.
    h = H(x, y)
    if h < -u or h > u + Z(x):
        raise No
    den = 1 - h * h
    if not den > 0:
        raise ValueError
    r = n((u * u - h) / (f * f))
    w = (u - u * h) / f
    z = sf((u * u - f * f * y - b * h) / d, w, den)
    l = sf((Z(x) - u * h) / f, w, den)
    return n(z, cy), n(l), r


def gc(x, y):
    # list v, x, y, w, t.
    h = Ha(x, y)
    if h < Z(cy) or h > u * u - f * f * x + b:
        raise No
    den = 1 - h * h
    if not den > 0:
        raise ValueError
    t = n((b * u - h) / (f * d), cy)
    v = sf((u * u - f * f * y - u * h) / f, (u - b * h) / d, den)
    w = sf((u * u - f * f * x - u * h) / f, (b - u * h) / f, den)
    return n(v, cy), n(w), t


def maybe(x, y):  # 5|3 ... 3|3 or 3|6
    h = H(x, y)
    return not (h < -u or h > u + Z(x)) or y.overlaps(eQ(x))


def upper(l):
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
        if l.overlaps(CX)
        else qq(z.lower()).union(qq(z.upper()))
    )
    return j, q


def atK(h, dd, e, both):
    # h on K|P'; dd on K|J. K can be long along M iff h=Y
    if h.overlaps(CY):
        return True
    if not maybe(h, dd):
        return False
    if e.overlaps(CY) or not (dd > c(24.33)) or dd.overlaps(c(A("21.62463", "0.00001"))):
        return True  # J trapezoid
    if dd.overlaps(eQ(h)):
        return True
    if H(h, dd).contains(-u) and maybe(e, (-Z(h) - u * u) / (f * f)):
        return True
    try:
        z, w, t = G(h, dd)
        if not maybe(e, w):
            return False
        if both and e < CY and not w.overlaps(eQ(e)):
            a, _, _ = G(e, w)
            return not a > c(24.5)
        return True
    except No:
        return False


def apex(z, r, k, l):  # P0 remote edges z, J2-I r, S has k,l
    if z < CY or z > c(24.5):
        raise No

    if k.overlaps(CY):
        return "Rfleg"
    if not maybe(k, l):
        raise No
    if not r > cx:
        return "J2leg"
    if z.overlaps(CY):
        if r.overlaps(eQ(CY)) or not k < c(15.753) or l.overlaps(eQ(k)):
            return "apexYs"
        try:
            _, w4, _ = G(CY, r)
            if H(k, l).contains(-u) and not w4 > c(24.33):
                return "apexYH"
            _, w3, _ = G(k, l)
            if w3.overlaps(w4):
                return "apexY"
        except No:
            pass
    # J2 triangle and both z<Y, apex=G.
    h = J(z, z)
    if h < -u:
        raise No
    # cos b0= -cos(angle(r,z,diag)+angle(60,diag,60))
    # Two angles at the same end of the diagonal.
    den = f * f * (1 - h * h)
    A0 = Z(z) - u * h
    B0 = u * (1 - h)
    b0 = n(sf(A0, B0, den))
    if not b0 > cx:
        return "b0high"
    if Ha(b0, r) < Z(cy):
        raise No
    if not k < c(15.753) or l.overlaps(eQ(k)):
        return "endS"
    _, required, _ = gc(b0, r)
    if H(k, l).contains(-u) and required.overlaps((-Z(k) - u * u) / (f * f)):
        return "endH"
    _, w3, _ = G(k, l)
    if not required.overlaps(w3):
        raise No
    return "apexG"


def test(g, C):
    j, q = upper(g)
    p, dd, e = gc(g, C)
    # Q1
    D1 = False
    try:
        v1, _, _ = gc(q, C)
        D1 = v1.overlaps(D(j))
    except No:
        pass
    # Q2 mandatory
    h, v, k = gc(C, q)  # reversed fold order h,C,q,v,k at Q
    if not atK(h, dd, e, not D1):
        raise No
    if not maybe(j, v):
        raise No
    if D1:
        return "D"
    if v.overlaps(eQ(j)):
        return "E"
    # H with H impossible, G strict at h even when H possible
    z, l, r = G(j, v)
    return apex(z, r, k, l)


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


def ep(g):
    h = u * u - f * f * g
    return sf((u - u * h) / f, (b - b * h) / d, 1 - h * h)


def testE(g):
    j, q = upper(g)
    p = ep(g)
    if not p > CY or not p < c(26):
        return "p"
    # Q H
    if H(p, q).contains(-u):
        if not (H(j, g) > u + Z(j) and j < c(26.2)):
            return "QH"
    # Q G
    _, v, _ = G(p, q)
    if v > q:
        raise No
    if v.overlaps(eQ(j)) and not (j < c(26.2) and H(j, v) > u + Z(j)):
        return "RE"
    z, l, r = G(j, v)
    if z > c(24.5) or z < CY:
        raise No
    # g must be in 30.4..32.5
    if not (g < c(30.4) and g > c(32.5)):
        return "g"
    # P1 apex
    h = J(p, p)
    a = sf((Z(p) - u * h) / f, (u - u * h) / f, 1 - h * h)
    if not a > q or not a > cx:
        return "a"
    _, fl, _ = gc(a, g)
    if not H(p, fl) < -u:
        return "flank"
    raise No


def runE(a, b, n):
    try:
        t = testE(c(A((a + b) / 2, (b - a) / 2)))
    except No:
        return 1
    except ValueError:
        t = "range"
    if n == 0:
        raise AssertionError((t, a, b))
    return runE(a, (a + b) / 2, n - 1) + runE((a + b) / 2, b, n - 1)


if __name__ == "__main__":
    print("Two lower E ends", runE(24.328125, 41.8125, 32), "intervals")
    print("Two lower G ends", run(24.328125, 41.8125, 0, 42, 48), "boxes")
