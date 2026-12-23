"""Rigorous rational enclosures of cos(pi-2*pi/n), without float rounding.

Machin's identity pi=16*atan(1/5)-4*atan(1/239) and alternating
series give rational pi bounds. On 0<=x<=2*pi/3, cos is decreasing;
its Taylor tail from term 1 onward is alternating with decreasing magnitude.
Two successive partial sums therefore enclose the cosine at each endpoint.
"""
from fractions import Fraction as Q
from functools import lru_cache


def atan_bounds(q, terms=64):
    x = Q(1, q)
    value = sum(((-1)**k * x**(2*k+1) / (2*k+1) for k in range(terms)), Q(0))
    other = value + (-1)**terms * x**(2*terms+1) / (2*terms+1)
    return min(value, other), max(value, other)


@lru_cache(None)
def pi_bounds():
    a, b = atan_bounds(5), atan_bounds(239)
    low, high = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
    # Outward coarsening avoids carrying enormous series denominators.
    scale = 1 << 128
    return Q(low.numerator*scale // low.denominator, scale), Q(
        -((-high.numerator*scale) // high.denominator), scale)


def cos_bounds(x, terms=32):
    term = value = Q(1)
    for k in range(1, terms + 1):
        term *= -x*x / ((2*k-1)*(2*k))
        value += term
    other = value - term*x*x / ((2*terms+1)*(2*terms+2))
    return min(value, other), max(value, other)


@lru_cache(None)
def side(n, scale=1 << 52):
    if not isinstance(n, int) or n < 3:
        raise ValueError('face size must be an integer >= 3')
    lo, hi = pi_bounds()
    # cos(pi-2*pi/n) = -cos(2*pi/n).
    lower = -cos_bounds(2*lo/n)[1]
    upper = -cos_bounds(2*hi/n)[0]
    low = lower.numerator * scale // lower.denominator
    high = -((-upper.numerator * scale) // upper.denominator)
    return low, high
