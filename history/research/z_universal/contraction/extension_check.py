"""Extra numerical inequalities in extension.tex."""

from flint import arb, ctx

ctx.prec = 160
unit = arb.pi() / 180
co = lambda a: (a * unit).cos()
si = lambda a: (a * unit).sin()


def bound(a, b):
    return (1 - 3 * (co(a) + co(b) + co(a) * co(b)) + 6 * si(a) * si(b)) / 8


assert bound(42, 19) < -arb(59) / 100
assert bound(22, 22) < -arb(78) / 100
print("Checked the two inequalities at U.")
