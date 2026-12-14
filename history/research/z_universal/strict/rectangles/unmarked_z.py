"""Arb inequalities for a terminal long base in the three-rectangle strip."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'roofs'))
from upper_check import remaining, dot, cross, Infeasible, root
from pent_checks import (arb, A, c, s, f, b, X, Y, x, y, K,
                         W, Z3, quad)

if not __debug__:
    raise RuntimeError("Enable assertions")

half = arb(1)/2
upper = arb("36.4")
xmin = f*c(upper)


def Q(word, a, i=1):
    return quad(tuple(180 - 360 // int(j) for j in word), a)[i]


def theta(l):
    return Q('4354', l)


def k(j):
    return Q('5336', j)


def p(j):
    return Q('5336', j, 2)


def ell(j):
    return Q('5363', j)


def pair(j, long):
    # Sectors at e in order 3,3,3,4,3, starting with the edge en.
    P = p(j)
    m = k(j) if long else P
    if K(m,P) < -f*c(26) or K(m,P) > -xmin:
        return True
    q, _, l = map(A, remaining(c(m), 60, c(P), 90))
    t = theta(l)
    if l < 26 or l > upper or q < k(t) or q > ell(t):
        return True
    if long:
        if not m > arb('21.7'):
            return False
        # Only an upper H pair and j' <= j still need a test.
        jp = Q('6335', m, 2)
        if jp > j:
            return True
        return q > 33 and k(jp) < 32
    return (W(P, q) > b and Q('5336', j, 3) > 42
            and p(t) > 22)


def five(a, g, first):
    # First three sectors first,3,3 with folds a,g between them.
    u = (c(first), -s(first)*c(a), s(first)*s(a))
    e = (1,0,0)
    h = (half,f,0)
    v = (Z3(g), f*(1+c(g))/2, f*s(g))
    t = dot(u,v)
    r = root((1-half/(1+t))/(1-t*t))
    w = tuple((i+j)/(2*(1+t))+r*n for i,j,n in zip(u,v,cross(u,v)))
    return A((half*half-dot(h,w))/(f*f)), A((half*half-t)/(f*f))


def exceptional(l):
    # n=C and the opposite short-base endpoint J is H.
    t = theta(l)
    q = ell(t)
    if q < Q('4336', l):
        return True
    m, P = five(l, q, 90)
    if m > x or P > X or P < x:
        return True
    j = Q("6335", P, 2)
    a = Q("5336", t, 3)
    C, r = five(a, m, 108)
    return C < k(j) or C > k(j) or (r > ell(j) and r > Q('5335', j))


def cover(domain, lo, hi, level=0):
    try:
        if domain(lo.union(hi)):
            return 1
    except Infeasible:
        return 1
    if level > 25:
        raise ArithmeticError(lo, hi)
    mid = (lo+hi)/2
    return cover(domain,lo,mid,level+1) + cover(domain,mid,hi,level+1)


if __name__ == '__main__':
    assert 0 < y < 16 and x < arb('21.7') and 41 < X < 42
    assert K(12,X) > -xmin and K(12,X) < -half and W(X,12) > b
    assert p(0) > 13 and k(y) > 30 and Q('5335',y) > 70
    assert Q('5335',8) > 94 and k(8) < 70
    assert Q('5335', Y) > 21 and Q('5335',22) > 31 and k(22) < 21
    assert k(y) < 31 and K(32,x) > -xmin and K(32,31) < -half
    for a in (21, 42):
        for t in (33, 42):
            assert W(a, t) > b
    assert Q('5335',42) < 16 and ell(42) < 20
    print('Long', cover(lambda j: pair(j, True), y, Y))
    print('Triangle', cover(lambda j: pair(j, False), y, Y))
    print('Exceptional', cover(exceptional, arb(26), upper))
