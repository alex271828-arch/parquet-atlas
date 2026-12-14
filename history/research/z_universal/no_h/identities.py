"""A second exclusion of the mixed orders, using only outer ray dot products."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "contraction/further"))
from hh_check import arb, c, s, b, d, f, X, Y, quad, H as K, d2 as Z3

one = arb(1)


def cosine_range(v, low=-one):
    """Intersect a cosine with its allowed range and enclose the positive sine."""
    if v > one or v < low:
        return None
    u = v.intersection(low.union(one))
    a = (one - u**2)
    if a < 0:
        return None
    return u, a.sqrt() if a > 0 else arb(0).union(a.upper().sqrt())


def J(a, ce, se):
    return (b - 2*d*f*(c(a)+ce) - 3*b*c(a)*ce + 3*s(a)*se)/4


def excluded(j, w, m):
    if j > Y or w > X or m > Y:
        return True
    _, k, l, _ = quad((108, 60, 60, 120), j)
    if not k.is_finite() or not l.is_finite():
        return False
    e = cosine_range((b/2 - K(k, w))/(d*f))
    if e is None:
        return True
    g = cosine_range((1 - 4*K(l, w))/3, c(25))
    if g is None:
        return True
    if not J(m, *e).overlaps(Z3(k)):
        return True
    partner = quad((108, 60, 108, 60), j)[1]
    if partner.is_finite() and not J(partner, *e).overlaps(Z3(w)):
        return True
    sigma = quad((108, 60, 60, 108), m)[1]
    if not sigma.is_finite():
        return False
    cg, sg = g
    return not ((1-3*(cg+c(sigma)+cg*c(sigma))+6*sg*s(sigma))/8).overlaps(Z3(l))


def check(domains, depth=60):
    if excluded(*(arb(lo).union(arb(hi)) for lo, hi in domains)):
        return 1
    if not depth:
        raise ArithmeticError(domains)
    i = max(range(3), key=lambda i: domains[i][1] - domains[i][0])
    a, b0 = domains[i]
    mid = (a+b0)/2
    return sum(check(domains[:i] + [part] + domains[i+1:], depth-1)
               for part in ((a,mid),(mid,b0)))


if __name__ == "__main__":
    print("Independent dot-product test, terminal boxes:",
          check([(21,38),(27,42),(15,38)]))
