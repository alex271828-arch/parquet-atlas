"""Arithmetic of local.tex. Run with Python 3.10, SymPy and python-flint."""

from sympy import sqrt, simplify, Rational
from flint import arb, ctx

h = Rational(1, 2)
c, d = (1 - sqrt(5)) / 4, -(1 + sqrt(5)) / 4  # cos 108 and cos 144
f, s, t = sqrt(3) / 2, sqrt(1 - c * c), sqrt(1 - d * d)
X, Y = sqrt(5) / 3, (1 - c) / (2 * s * f)  # capital variables carry cosines below
U, V = (c - h * d) / (f * t), (h - c * d) / (s * t)
x = 1 - 2 * U * U


def same(a, b):
    assert simplify(a - b) == 0, (a, b)


# Folds of B, 566.
same((h * h - c) / (f * f), X)
# Diagonal 144 and the two triangles in C.
same(-h * h - f * f * X, d)
same(c * h - s * f * Y, d)
same((h + h * d) / (f * t), U)
same((-h - h * d) / (f * t), -U)
# u+v=180-Y follows by the positive square root.
assert U > 0 and V > 0 and Y > 0
same((1 - U * U) * (1 - V * V), (Y + U * V) ** 2)
# Diagonal 108 of the cut-off 60,60 pair. Its base angles are Y.
same(h * h - f * f * X, c)
same((h - h * c) / (f * s), Y)
# At a=Y,b=x in G we have r0.r3=cos108, and r0.r2=cos144.
same(h + d, c)
base = c * (h * h - f * f * x) - s * Y * f * h * (1 + x)
assert c > base
same((c - base) ** 2, (1 - c * c) * (1 - Y * Y) * f * f * (1 - x * x))

ctx.prec = 160
unit = arb.pi() / 180
co = lambda a: (a * unit).cos()
si = lambda a: (a * unit).sin()
deg = lambda z: z.acos() / unit
X = deg(arb(5).sqrt() / 3)
Y = deg((1 - co(108)) / (2 * si(108) * si(60)))
u = deg((co(108) - co(60) * co(144)) / (si(60) * si(144)))
v = deg((co(60) - co(108) * co(144)) / (si(108) * si(144)))
x, y = 180 - 2 * u, u - v
assert 41 < X < 42 and 37 < Y < 38 and 21 < x < 22 and 15 < y < 16
# C
assert deg(co(120) * co(60) - si(120) * si(60) * co(x)) > 161
assert deg((co(108) - co(60) * co(161)) / (si(60) * si(161))) < 55
# E
assert deg((co(60) * co(108) - 2 * co(108)) / (si(60) * si(108))) < 56
z = co(60) * co(108) - si(60) * si(108) * co(y)
assert 2 * ((co(108) - co(60) * z) / (si(60) * (1 - z * z).sqrt())).asin() / unit > 70
# G
f = si(60)
h = co(60)
assert (
    co(108) * (h * h - f * f * co(19))
    - si(108) * co(y) * f * h * (1 + co(19))
    + si(108) * si(y) * f * si(19)
) < -arb(55) / 100

print("All local fold identities and numerical inequalities checked.")
