"""Outward interval proof for an HH short base with apices on the long base."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "contraction/further"))
from apex_check import A, c, b, d, X, Y, E, sn, transfer, No, link as five
from GG_check import link


def box(lo, hi):
    # All endpoints in the subdivision are exactly representable dyadics.
    return c(A((lo + hi) / 2, (hi - lo) / 2))


def K(x, y):
    return (1 - 3 * (x + y + x*y) + 6 * sn(x) * sn(y)) / 8


def exclude(j, w):
    # Inputs and outputs are cosines of folds. No denotes an impossible link.
    if j < c(Y) or w < c(X):
        return True
    _, _, k, _, l, partner = transfer(j)
    _, s, h = five(l, w)
    if h < c(25):
        return True
    m, _, _ = link(w, k, r=b, w=d)
    if m > c(15) or m < c(38) or not s.overlaps(E(m)):
        return True
    other, _, _ = link(k, w, r=b, w=d)
    return not partner.overlaps(other)


def verify(*domains, depth=40):
    try:
        if exclude(*(box(lo, hi) for lo, hi in domains)):
            return 1
    except No:
        return 1
    except ValueError:
        pass  # A denominator or inverse cosine requires subdivision.
    if not depth:
        raise ArithmeticError(domains)
    i = max(range(2), key=lambda i: domains[i][1] - domains[i][0])
    lo, hi = domains[i]
    mid = (lo + hi) / 2
    return sum(verify(*domains[:i], half, *domains[i+1:], depth=depth-1)
               for half in ((lo, mid), (mid, hi)))


if __name__ == '__main__':
    assert K(c(27), c(X)) < -A(0.5)
    assert transfer(c(21))[4] > c(27) and transfer(c(21))[2] > c(21)
    assert (5 - 9*c(25)**2)/8 > b
    print('HH at two apices, terminal rectangles:', verify((21, 38), (27, 42)))
