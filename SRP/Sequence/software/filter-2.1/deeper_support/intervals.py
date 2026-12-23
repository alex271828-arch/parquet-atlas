"""Outward dyadic enclosures for regular polygons and squared distances, with endpoints in units of 2^-60."""

from functools import lru_cache
from math import isqrt
from standard_support.angle_intervals import side


S = 1 << 60
ZERO, ONE = (0, 0), (S, S)


class Empty(Exception):
    """A necessary interval was proved empty."""


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def neg(a):
    return -a[1], -a[0]


def mul(a, b):
    p = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1])
    return min(p) // S, -(-max(p) // S)


def sq(a):
    lo = 0 if a[0] <= 0 <= a[1] else min(a[0]**2, a[1]**2)
    return lo // S, -(-max(a[0]**2, a[1]**2) // S)


def sqrt(a):
    if a[1] < 0:
        raise Empty("negative_radicand")
    hi = isqrt(a[1]*S)
    return isqrt(max(a[0], 0)*S), hi + (hi*hi != a[1]*S)


def div(a, b):
    # All denominators come with a positive lower bound.
    if b[0] <= 0:
        raise ArithmeticError("uncertain interval denominator")
    return mul(a, (S*S // b[1], -( -(S*S) // b[0])))


def meet(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    if lo > hi:
        raise Empty("disjoint_intervals")
    return lo, hi


@lru_cache(maxsize=9)
def turn(n):
    if n in (3, 4, 6):
        c = {3: (-S//2, -S//2), 4: ZERO, 6: (S//2, S//2)}[n]
    else:
        c = neg(side(n, S))
    return c, sqrt(sub(ONE, sq(c)))


@lru_cache(maxsize=9)
def polygon(n):
    """Unit polygon with first edge from (0,0) to (1,0) and positive second coordinate."""
    c, s = turn(n)
    x, y, dx, dy = ZERO, ZERO, ONE, ZERO
    result = []
    for _ in range(n):
        result.append((x, y))
        x, y = add(x, dx), add(y, dy)
        dx, dy = sub(mul(c, dx), mul(s, dy)), add(mul(s, dx), mul(c, dy))
    return tuple(result)
