"""Additional numerical inequalities in ten.tex, pages 3, 6 and 7.

The previous local inequalities have their own verifier in
../contraction/further/verify.py. This file uses no catalogue.
"""
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")

ctx.prec = 144
deg = arb.pi() / 180
s = arb(3).sqrt() / 2
b = (1 - arb(5).sqrt()) / 4
d = (1 - b * b).sqrt()
Y = ((1 - b) / (2 * d * s)).acos()
a = arb.pi() - Y


def K(r, t):
    r, t = r * deg, t * deg
    return ((1 - 3 * (r.cos() + t.cos() + r.cos() * t.cos())) / 8
            + 3 * r.sin() * t.sin() / 4)


def diff(e):
    return (b / 4 - d*s*(a.cos() + e.cos()) / 2 - 3*b*a.cos()*e.cos() / 4
            + 3*a.sin()*e.sin() / 4 - (1+b) / 2 + d*s*e.cos())


assert 100*K(22, 22) < -78 and 100*K(42, 19) < -59
assert 100*diff(arb(0)) > 13 and 100*diff(Y) > 36
z = b / 2 - d * s * (17 * deg).cos()
q = 2 * ((b - z / 2) / (s * (1 - z*z).sqrt())).asin() / deg
p = 2 * ((arb(1) / 2 - z*b) / (d * (1 - z*z).sqrt())).asin() / deg
assert q < 68 and p > 81
assert (arb(1) / 3).acos() > 70*deg
assert (-b / (2*d*s)).acos() < 80*deg
assert (-(1+b) / (2*d*s)).acos() > 114*deg
print("All additional local inequalities passed.")
