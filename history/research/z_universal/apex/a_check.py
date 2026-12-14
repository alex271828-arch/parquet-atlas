"""Local interval inequalities for part_a.tex. No catalogue input."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "contraction/further"))
from apex_check import A, X, Y, ang, c, b, d, sn, link, transfer, H, Z, D, No

if not __debug__:
    raise RuntimeError("Enable assertions")

half = A(1) / 2


def split(lo, hi, test, depth=32):
    """Uncertain evaluations subdivide, including partially undefined boxes."""
    try:
        if test(lo.union(hi)):
            return 1
    except (No, ValueError):
        pass
    if not depth:
        raise ArithmeticError((lo, hi))
    mid = (lo + hi) / 2
    return (split(lo, mid, test, depth - 1)
            + split(mid, hi, test, depth - 1))


def middle(m):
    # W has fold D(t) on the pentagon, and h on WJ.
    ell, t, k, i, h, _ = transfer(c(m))
    partner = transfer(t)[5]
    return link(partner, h, p=b, t=d)[1] > c(13)


def small(m):
    # If m <= 9.95, show that the other spoke on A is below 21.5.
    ell, t, k, i, h, _ = transfer(c(m))

    def spoke(q):
        if q < ell or q > k:
            return True
        return link(ell, q)[0] > c(A("21.5"))

    return spoke_box(c(62), c(46), spoke, 12)


def spoke_box(lo, hi, test, depth):
    try:
        if test(lo.union(hi)):
            return True
    except (No, ValueError):
        pass
    if not depth:
        return False
    mid = (lo + hi) / 2
    return (spoke_box(lo, mid, test, depth-1)
            and spoke_box(mid, hi, test, depth-1))


if __name__ == "__main__":
    diag = -half * half - 3 * c(X) / 4
    den = sn(c(60)) * sn(diag)
    y = 180 - ang((-half - half * diag) / den) - ang((half - b * diag) / (d * sn(diag)))
    x = Y - y
    assert A("15.75") < y < A("15.753") and A("21.5") < x < 22
    assert H(c(80), c(x)) > half + Z(c(80))
    assert D(c(30), c(30)) > b
    assert b + (1 - 3 * c(30) * c(X)) / 4 < -half

    assert transfer(c(A("9.95")))[2] < c(46)
    assert transfer(c(8))[0] > c(62)
    print("C,C. Upper section", split(A("9.95"), A("15.753"), middle))
    print("C,C. Lower section", split(A(8), A("9.95"), small))

    ell, _, k, _, _, _ = transfer(c(A("13.6")))
    q, a, beta = link(ell, c(X))
    assert k < c(36) < q < c(35) and beta > c(49)
    assert (3*c(26)*(1-c(49)) - 1 - 3*c(49)
            + 6*sn(c(49))*sn(c(26))) < 0
    for q in [c(35), c(42)]:
        for r in [c(26), c(42)]:
            assert (-1 + 3*q - 3*(1+q)*r + 6*sn(q)*sn(r))/8 > b
    print("B,C. All comparisons passed.")
