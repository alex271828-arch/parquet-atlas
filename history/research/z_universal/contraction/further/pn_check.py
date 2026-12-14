"""Exclude PNPPN by enclosing one spoke angle at the exceptional vertex."""

from m_check import T, link
from bases_check import A, No, H, Z, CY, CX, c, b, d, f, u, sn, ep, Ha, D, J, eQ, maybe, sf


def angle(x):
    return x.acos() / T


def inter(a, r):
    if a < c(80) or a > c(8):
        raise No
    H0 = H(a, r)
    if H0 < -u or H0 > u + Z(a):
        raise No

    e, z, g = link(a, r, p=b, t=d)
    if e > c(8) or e < c(65) or g > 1 or z > 1 or z < CX:
        raise No
    return e, z, g


def center(q, r):
    m, d0, e = link(q, r, r=b, w=d)
    if m > c(8) or m < c(15.753) or d0 > 1 or e < c(65) or e > CY:
        raise No
    if Ha(q, r) > b + u * u - f * f * q:
        raise No
    if H(m, q) < -u or H(m, q) > u + Z(m):
        raise No
    return m, d0, e


def tr(a):
    z = Z(a)

    def ang(h, t, p):
        return angle((p - h * z) / (t * sn(z)))

    return c(180 - ang(u, f, b) - ang(-u, f, u))


def testPN(q):
    p, _, w = link(q, q)
    if p > 1 or w > 1 or p < c(65) or w < c(79):
        raise No
    a = ep(w)
    if a > c(8) or a < c(56):
        raise No
    v, t, h = inter(a, p)
    m, l, e = center(q, t)
    # Test H at J, choosing a side with X triangular for the second order.
    if not (h > c(28) and l > c(21) and e < c(40.4) and t > c(21.62)):
        return "bounds"
    if (Ha(l, h) - u * u + f * f * h).overlaps(b):
        return "H-X"
    if (Ha(l, h) - u * u + f * f * l).overlaps(b) and (-u * u - f * f * h).overlaps(Z(D(e))):
        return "H"
    if Ha(l, h) < Z(c(8)):
        raise No
    w1, v1, e1 = link(l, h, r=b, w=d)
    w2, v2, e2 = link(h, l, r=b, w=d)
    # Pick one X triangular.
    if (w2.overlaps(D(v)) or (not v > CY and not w2 > CY)) and maybe(e, v2):
        return "Y"
    if not w1.overlaps(D(e)):
        raise No
    # If second X has a leg against P0 it forces a neighboring small fold.
    u1 = D(e)
    if not (e < c(47) and u1 > c(30) and J(c(30), c(18)) < -u):
        return "e"
    # Both T. Last two mixed folds u1 agree on P0 in G.
    z = J(u1, u1)
    if z < -u:
        raise No
    if not z > -u:
        return "C"
    if not (1 - z * z) > 0:
        raise ValueError
    a0 = sf((Z(u1) - u * z) / f, (u - u * z) / f, 1 - z * z)
    k0 = (u * u - z) / (f * f)
    if not a0 > c(13):
        return "a0"
    if H(e, a0).contains(-u) or a0.overlaps(tr(e)) or a0.overlaps(eQ(e)):
        return "corner"
    if not maybe(e, a0):
        raise No
    _, c1, _ = inter(e, a0)
    if not c1 > c(13):
        return "c1"
    # Apex of the two equal triangles
    if Ha(k0, c1) < -u and not Ha(k0, c1) < Z(c(8)):
        _, d1, _ = link(c1, k0, r=b, w=d)
        if d1.overlaps(c1):
            return "G"
    elif not Ha(k0, c1) < -u:
        return "apex"
    raise No


def sweep(fn, lo, hi, dep=27):
    try:
        v = fn(c(A((lo + hi) / 2, (hi - lo) / 2)))
    except No:
        return 1
    except ValueError:
        v = "den"
    if not dep:
        raise AssertionError((v, lo, hi))
    mid = (lo + hi) / 2
    return sweep(fn, lo, mid, dep - 1) + sweep(fn, mid, hi, dep - 1)


if __name__ == "__main__":
    from E3_check import adjacent

    for x in (A("8.12"), 80):
        assert H(c(x), c(64)) > u + Z(c(x))
    assert adjacent((108, 60, 60, 120), 47) < 18
    assert adjacent((108, 60, 60, 120), A("40.4")) < A("24.5")
    print("PNPPN", sweep(testPN, 30, 64, 36), "intervals")
