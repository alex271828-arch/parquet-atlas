"""No trapezoid at U=33333. All unit-sphere angles in degrees."""

from m_check import A, T, Y, b, d, u, f, c, s, Z
from E3_check import adjacent, outer


def lower(t, i):
    # h side fold between first two 60 sectors after the mixed t.
    w = outer(t, i)
    if w < -u or w > u + Z(c(i)):
        return None
    # Unit fourth ray solves two dot products equal to 1/2.
    sin = 1 - w * w
    r4 = u * (Z(c(i)) + u) / (1 + w)
    disc = (1 - w) * (u + w)
    if disc < 0:
        return None
    if not disc > 0:
        coeff = A(0.5, 0.5) * disc.upper().sqrt() / sin
    else:
        coeff = disc.sqrt() / sin
    # project onto second pentagon ray
    triple = f * (s(t) * (b * f * c(i) + d * u) + f * s(i) * c(t))
    return (u * u - r4 + coeff * triple) / (f * f)


def check(t0, t1, i0, i1, bound, depth=32):
    t = A((t0 + t1) / 2, (t1 - t0) / 2)
    i = A((i0 + i1) / 2, (i1 - i0) / 2)
    ch = lower(t, i)
    if ch is None or ch > c(bound):
        return 1
    assert depth, (t, i, ch)
    if t1 - t0 > i1 - i0:
        t2 = (t1 + t0) / 2
        return check(t0, t2, i0, i1, bound, depth - 1) + check(t2, t1, i0, i1, bound, depth - 1)
    i2 = (i1 + i0) / 2
    return check(t0, t1, i0, i2, bound, depth - 1) + check(t0, t1, i2, i1, bound, depth - 1)


def K(x, y):
    return (1 - 3 * c(x) - 3 * c(y) - 3 * c(x) * c(y)) / 8 + 3 * s(x) * s(y) / 4


if __name__ == "__main__":
    for e in [A("8.12"), 16]:
        assert outer(64, e) > u + Z(c(e))
    assert Z(c(64)) < -u
    for a0, a1, h, r in [
        (37, 47, 22, 41),
        (47, 53, 19, 48),
        (53, 56, 17, 52),
        (56, 57, A("16.5"), 53),
        (57, 59, 10, 55),
        (59, 64, 7, 61),
    ]:
        t = adjacent((120, 60, 60, 108), a1)
        limb = adjacent((120, 60, 108, 60), t)
        print(a0, a1, h, r, "limits", t, limb, K(h, r))
        assert limb < r and K(h, r) < -u
        if a0 > 37 and a0 < 57:
            assert adjacent((60, 120, 60, 108), a0) < h
        if a0 >= 57:
            print("boxes", check(a0, a1, 8.119140625, 16, h))
    for e in [16, Y]:
        assert outer(57, e) > u + Z(c(e))
    assert adjacent((108, 60, 120, 60), 57) < A("8.12")
    assert adjacent((108, 120, 60, 60), A("8.12")) < 64
