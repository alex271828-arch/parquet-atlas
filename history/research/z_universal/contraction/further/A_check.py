"""Arb checks for the two parallelogram lemmas."""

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
for a, q, c, bound in [(60, 120, 168, 94), (120, 168, 60, 94), (60, 168, 120, 87)]:
    assert 13 < 180 - angle(a, q, c) < bound
z = lambda v: (1 - 3 * co(v)) / 4
h1 = lambda t, r: (1 - 3 * (co(t) + co(r) + co(t) * co(r)) + 6 * si(t) * si(r)) / 8
h2 = lambda p, t: (
    b * (1 - 3 * co(t)) / 4 - d * s * co(p) * (1 + co(t)) / 2 + d * s * si(p) * si(t)
)
F = lambda p, r: (
    -b * (1 + 3 * co(r)) / 4 - d * s * co(p) * (1 - co(r)) / 2 + d * s * si(p) * si(r)
)
assert arb(-30) / 100 > b
for t, r in product((90, 94), (15, 94)):
    assert h1(t, r) - z(t) > arb(-30) / 100
    assert F(180 - t, r) > arb(51) / 100
for t, r in product((90, 94), (13, 15)):
    assert h1(t, r) > arb(-73) / 1000
    assert h2(t, r) > arb(33) / 100
assert (z(15) + s / (2 * d)) / (arb(1) / 2 + s * b / d) < arb(-87) / 1000
assert (z(15) + d / (2 * s)) / (b + d / (2 * s)) < arb(311) / 1000
for t, r in product((13, 94), (90, 94)):
    assert h1(t, r) - z(t) > arb(40) / 100
for p in (37, 90):
    assert F(180 - p, 94) > arb(88) / 100
assert F(90, x) > arb(59) / 100
diag = deg(b / 2 - s * d * co(y))
assert 180 - angle(60, diag, 108) - angle(60, diag, 120) < 32
assert h1(42, 22) < -arb(57) / 100
assert h1(30, 30) - arb(1) / 4 + 3 * co(30) ** 2 / 4 > b
assert b + arb(1) / 4 - 3 * co(42) * co(30) / 4 < -arb(54) / 100
print("Verified the numerical comparisons for the parallelogram and U lemmas.")
