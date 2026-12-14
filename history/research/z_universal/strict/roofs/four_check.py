"""Comparison links for four.tex. Degrees throughout. No input catalogue."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'forced'))
from pent_checks import arb, A, b, c, s, f, X, y, alpha, K, Z3, W, quad

if not __debug__:
    raise RuntimeError('Enable assertions')

half, zero = arb(1) / 2, arb(0)


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def cross(u, v):
    return tuple(u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3))


def five(a, r):
    """Given a,r in cyclic folds a,r,m,p,q, return m,p,q.

    Construct unit rays 0,1,2,3 with the given folds on rays 1,2.
    Ray 4 is determined by its inner products 1/2 with rays 0 and 3
    and the positive sign of det(0,3,4).
    """
    u = (half, -f * c(a), f * s(a))
    v = (Z3(r), half * f * (1 + c(r)), f * s(r))
    h = dot(u, v)
    assert -half < h < 1
    z = ((1 - half / (1 + h)) / (1 - h * h)).sqrt()
    w = tuple((i + j) / (2 * (1 + h)) + z * k for i, j, k in zip(u, v, cross(u, v)))
    rays = (u, (1, zero, zero), (half, f, zero), v, w)
    for j in range(5):
        n = cross(rays[j - 1], rays[j])
        assert all(dot(n, rays[(j + k) % 5]) > 0 for k in (1, 2, 3))
    return tuple(A((1 - 4 * dot(rays[j - 1], rays[(j + 1) % 5])) / 3) for j in (3, 4, 0))


def D4(a):
    return quad((60, 60, 60, 60), a)[1]


def H(j):
    return quad((108, 60, 60, 120), j)[3]


def C(v):
    return quad((120, 60, 108, 60), v)


if __name__ == '__main__':
    assert D4(73) > 68 and D4(105) > X
    assert quad((120, 60, 60, 60), 105)[1] < 5
    assert K(105, 0) > Z3(62)
    t = D4(84)
    q = arb('13.7')
    u, w, v = five(t, t)
    assert q < u < 14 and q < v < 14 and w > 83
    assert K(84, 14) < 0
    assert five(84, q)[2] < q
    for r0 in ['10.5', '14.5', '21', '21.5']:
        m, p, rp = five(alpha, arb(r0))
        if r0 == '10.5':
            assert m > alpha and p > 35
        if r0 == '14.5':
            assert m > 63 and p > X
        if r0 == '21':
            assert m > 53 and p > 51
        if r0 == '21.5':
            assert m > 52 and rp < arb(r0)
        print('r', r0, 'm,p,r\u2032', m, p, rp)
    assert C(51)[1] < y and C(51)[2] > 46 > H(arb('24.5'))
    assert C(53)[2] > arb('48.3') > H(y)
    assert W(35, 35) > b
    u, w, v = five(63, 63)
    assert u < 8 and v < 8 and w > 94
    print('Four-acute comparison links passed.')
