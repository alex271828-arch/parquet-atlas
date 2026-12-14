"""Arb enclosures for the supplementary m_cases and special lemmas."""

from itertools import product
from flint import ctx, arb

ctx.prec = 160
unit = arb.pi() / 180
co = lambda t: (t * unit).cos()
si = lambda t: (t * unit).sin()
deg = lambda z: z.acos() / unit
angle = lambda a, b, c: deg((co(c) - co(a) * co(b)) / (si(a) * si(b)))
b, s, d = co(108), si(60), si(108)
X = deg(arb(5).sqrt() / 3)
Y = deg((1 - b) / (2 * s * d))
u = angle(60, 144, 108)
v = angle(108, 144, 60)
x, y = 180 - 2 * u, u - v
z = lambda t: b / 2 - d * s * co(t)
H = lambda a, e: (
    b / 4 - d * s * (co(a) + co(e)) / 2 - 3 * b * co(a) * co(e) / 4 + 3 * si(a) * si(e) / 4
)
F = lambda p, r: (
    -b * (1 + 3 * co(r)) / 4 - d * s * co(p) * (1 - co(r)) / 2 + d * s * si(p) * si(r)
)
# H bounds and C opposite fold.
D = deg(z(y))
assert 180 - angle(108, D, 60) - angle(120, D, 60) < 49
assert 30 < 180 - angle(60, D, 108) - angle(60, D, 120) < 32
D = deg(-b / 2 - d * s * co(arb(404) / 10))
assert 180 - angle(108, D, 120) - angle(60, D, 60) < arb(244) / 10
D = deg(-arb(1) / 4 - 3 * co(46) / 4)
assert 180 - angle(60, 108, D) > arb(415) / 10
assert 2 * deg((1 + 3 * co(46)) / 4) < 85
assert deg(-3 * b / (2 * s * d)) - Y < 19
# Exceptional stars.
assert deg(arb(1) / 3) > 70
assert deg((1 + b) / (2 * d * s)) > 65
for a, e in product((65, 94), (15, 94)):
    assert H(a, e) - arb(1) / 2 - z(e) > arb(4) / 100
M = deg(-b / (2 * s * d))
assert M - deg((arb(1) / 2 - b * b) / (d * d)) < 16
t = z(16)
assert 2 * ((b - t / 2) / (s * (1 - t * t).sqrt())).asin() / unit > 70
assert F(86, x) > arb(59) / 100
print("Verified both propagation and exceptional-link numerical comparisons.")
