"""Directed enclosures for F.tex and covered.tex, in degrees."""

from flint import arb, ctx
from itertools import permutations

ctx.prec = 160
unit = arb.pi() / 180
co = lambda a: (unit * a).cos()
si = lambda a: (unit * a).sin()
deg = lambda q: q.acos() / unit
angle = lambda a, b, c: deg((co(c) - co(a) * co(b)) / (si(a) * si(b)))
b, d, s = co(108), si(108), si(60)
L = deg(-3 * b / (2 * d * s))
assert arb(5575) / 100 < L < arb(5576) / 100


def transfer(word, a):
    q, r, h = [dict(zip("356", (60, 108, 120)))[x] for x in word[1:]]
    D = deg(b * co(h) - d * si(h) * co(a))
    E = 180 - angle(108, D, h) - angle(q, D, r)
    J = 180 - angle(h, D, 108) - angle(r, D, q)
    return E, J


for w, lo, hi in [("5336", 11, 12), ("5363", 8, 9), ("5353", 24, arb(49) / 2)]:
    assert lo < transfer(w, L)[0] < hi
assert transfer("5633", L)[1] < 0
# For 5533 the exact 2b endpoint is excluded by strict convexity.
assert deg(2 * b) > 120

z = lambda e: b / 2 - d * s * co(e)


def H(a, e):
    return (
        b / 4 - d * s * (co(a) + co(e)) / 2 - 3 * b * co(a) * co(e) / 4 + 3 * si(a) * si(e) / 4
    )


for e, t in [(24.5, 9), (60, 15)]:
    assert H(L, e) - z(e) - arb(1) / 2 > arb(t) / 100
for e, t in [(60, 20), (180, 9)]:
    assert H(L, e) - z(L) - arb(1) / 2 > arb(t) / 100
assert H(24.5, 24.5) < -arb(505) / 1000
a = deg(-(1 + b) / (2 * d * s))
assert arb(11480) / 100 < a < arb(11481) / 100
assert -8 < transfer("5363", a)[0] < -7
assert -73 < transfer("5633", a)[1] < -72
assert -6 < transfer("5336", a)[0] < -5
assert (d * s / 2 + b * s * s * co(a)) * si(130) + s * s * co(130) * si(a) < -arb(4) / 100
for e in [0, 130]:
    assert H(a, e) - z(e) - arb(1) / 2 > arb(6) / 100
assert 180 - a > 65
m = deg(-b / (2 * d * s))
assert 79 < m < 80
# Extremal triangles for C and G in exceptional.tex
for sides in [(60, 120, 168), (108, 120, 120)]:
    for v in set(permutations(sides)):
        assert 180 - angle(*v) < 94
print("Verified the pentagon-cycle inequalities and grouped triangle bounds.")
