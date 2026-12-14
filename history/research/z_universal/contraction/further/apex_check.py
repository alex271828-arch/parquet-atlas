"""Branch bounds around the exceptional triangular apex, in cosine coordinates."""

from m_check import A, T, b, d, u, f, c, X, Y, edge, sn, root, H, Z, link, No


def ang(a):
    if not -1 < a < 1:
        raise ValueError
    return a.acos() / T


def transfer(m):
    z = Z(m)

    def base(t, d, g):
        return ang((g - t * z) / (d * sn(z)))

    l = base(u, f, b)
    r = base(b, d, u)
    p = base(u, f, -u)
    q = base(-u, f, u)
    return (
        c(180 - l - q),
        c(180 - r - p),
        c(180 - l - p),
        c(180 - r - q),
        (-u * u - z) / (f * f),
        c(180 - r - l),
    )


def E(m):
    z = Z(m)
    return 1 - 2 * (b - z / 2) ** 2 / (f * f * (1 - z * z))


def at_T(a, r):
    L, t, k, i, s, D = transfer(a)
    if any(r.overlaps(n) for n in (L, k, E(a))):
        return
    h = H(a, r)
    if h < -u or h > u + Z(a):
        raise No
    return link(a, r, p=b, t=d)


def test(lo, hi):
    m = c(A((lo + hi) / 2, (hi - lo) / 2))
    l, t, k, i, x, d0 = transfer(m)
    p, _, w = link(k, k)
    if p > k or p < l:
        raise No
    if p.overlaps(l):  # C at remaining two ends forces two A, B at W.
        if w.overlaps(c(X)):
            return "C"
    # H would give k=X and five X. Alternation impossible.
    # G,G. Obtain q and outgoing d,e
    e, q, D = link(m, p, p=b, t=d)
    if q > 1 or D > 1:
        raise No
    # W: folds q,w in G. Fourth fold must be q.
    a, r, a2 = link(q, w, r=b, w=d)
    if not r.overlaps(q):
        raise No
    if a < c(Y) or a2 < c(Y):
        raise No  # or else both adjacent P such, impossible
    j = at_T(a, D)
    if not j:
        return "J"
    if not j[1] > c(13):
        return "Z"
    o = at_T(e, j[1])
    if not o:
        return "O"
    if not o[0] > c(A("15.752")):
        return "M"
    raise No


def count(fn, lo=8, hi=16, dep=32):
    try:
        v = fn(lo, hi)
    except No:
        return 1
    except ValueError:
        v = "numerical"
    if not dep:
        raise ArithmeticError((lo, hi, v))
    mid = (lo + hi) / 2
    return count(fn, lo, mid, dep - 1) + count(fn, mid, hi, dep - 1)


if __name__ == "__main__":
    print(count(test))


def upper_h(t):
    z = -b / 2 - d * f * t
    return c(180 - ang((b + z / 2) / (f * sn(z))) - ang((u - z / 2) / (f * sn(z))))


def D(r, t):
    return -A(1) / 8 - 3 * (r + t - r * t) / 8 + 3 * sn(r) * sn(t) / 4


def testC(lo, hi):
    m = c(A((lo + hi) / 2, (hi - lo) / 2))
    l, t, k, i, x, d0 = transfer(m)
    if t > c(Y):  # m>y needs no further check
        raise No
    if not D(k, upper_h(t.lower())) > b:
        return "CH"
    if hi < 8.12:
        raise No
    # G/H at W of A with both other ends C. The triangle transfers
    # the fold t at its C corner to the opposite end, giving D(t).
    d0 = transfer(t)[5]
    if H(d0, x).overlaps(-u):
        return "H"
    if H(d0, x) < -u:
        raise No
    a, q, w = link(d0, x, p=b, t=d)
    if q > c(13):
        raise No
    if q < c(X):
        return "G"
    if hi >= 9.95:
        return "threshold"
    raise No


if __name__ == "__main__":
    print(count(testC))
if __name__ == "__main__":
    l, t, k, i, x, d0 = transfer(c(A("9.95")))
    assert link(l, k)[0] > c(A("21.5"))
    assert c(A("37.377")) > c(Y)
    assert (-b / 2 + d * f) < 1


def testU(lo, hi):
    # Independent elimination via (ell,q) box.
    low = transfer(c(A("9.95")))
    top = transfer(c(A(8)))

    def box(v, w, dep):
        q = c(A((v + w) / 2, (w - v) / 2))
        l = c(A((lo + hi) / 2, (hi - lo) / 2))
        if q > low[2] or l > low[0] or l < top[0] or q < l:
            return
        try:
            if link(l, q)[0] > c(A("21.5")):
                return
        except No:
            return
        except ValueError:
            pass
        if not dep:
            return True
        z = (v + w) / 2
        return box(v, z, dep - 1) or box(z, w, dep - 1)

    if box(46, 62, 14):
        return "U"
    raise No


if __name__ == "__main__":
    print(count(testU, 54, 62))
    for r in (X, A(94)):
        assert (
            -b * (1 + 3 * c(r)) / 4
            + d * f * c(80) * (1 - c(r)) / 2
            + d * f * (80 * T).sin() * (r * T).sin()
            > u
        )
if __name__ == "__main__":
    si = lambda a: (T * a).sin()
    diag = -u * u - f * f * c(X)
    y = 180 - ang((-u - u * diag) / (f * sn(diag))) - ang((u - b * diag) / (d * sn(diag)))
    assert A("15.75") < y < A("15.753")
    assert transfer(c(A("8.12")))[2] > c(53)
    Z3 = lambda a: u * u - f * f * c(a)
    L = lambda a, r: (1 - 3 * (c(a) + c(r) + c(a) * c(r)) + 6 * si(a) * si(r)) / 8
    assert b + Z3(53) < -u
    assert L(X, 35) < Z3(30)
    for a in [35, X]:
        assert 3 * (1 + c(X)) * si(a) / 8 + 3 * si(X) * c(a) / 4 > A(".78")
    assert 3 * si(35) * A(".95") / 4 - 3 * (1 - c(X)) * A(".27") / 8 > A(".38")
    assert A(".38") * A(".78") * A(".85") > u * u
    a = d * f * c(y) / 2 + 3 * b / 4
    g = d * f * si(y)
    assert a * a + g * g < A(".28") ** 2
    for q in [30, X]:
        assert a * si(q) + g * c(q) > A(".27")
