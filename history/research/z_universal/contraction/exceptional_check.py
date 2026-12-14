from flint import arb, ctx

ctx.prec = 128
unit = arb.pi() / 180
c = lambda a: (a * unit).cos()
s = lambda a: (a * unit).sin()
A = lambda v: v.acos() / unit


def angle(a, b, c0):
    return A((c(c0) - c(a) * c(b)) / (s(a) * s(b)))


def h(a, b):
    return (
        c(108) * (1 - 3 * c(b)) / 4
        - s(108) * c(a) * s(60) * (1 + c(b)) / 2
        + s(108) * s(a) * s(60) * s(b)
    )


z = lambda a: c(108) / 2 - s(108) * s(60) * c(a)


def cover(f, *ranges):
    ar = tuple(arb((a + b) / 2, (b - a) / 2) for a, b in ranges)
    if f(*ar):
        return
    a, b = max(ranges, key=lambda e: e[1] - e[0])
    assert b - a > 1e-7, ar
    i = ranges.index((a, b))
    for p in [(a, (a + b) / 2), ((a + b) / 2, b)]:
        cover(f, *ranges[:i], p, *ranges[i + 1 :])


cover(lambda a, b: h(a, b) - z(a) > arb(1) / 2, (6, 94), (70, 94))
for m, n in [(6, 54), (16, 16)]:
    cover(lambda a, b: h(a, b) < -arb(1) / 2, (0, m), (0, n))
assert 180 - angle(60, A(z(16)), 108) * 2 < 94


def C(t):
    d = A(-arb(1) / 4 - 3 * c(t) / 4)
    w = 180 - angle(120, d, 60) - angle(60, d, 108)
    p = 180 - angle(60, d, 120) - angle(108, d, 60)
    return w < 16 and p < 6


cover(C, (70, 94))


def U(d):
    t = 180 - angle(120, d, 60) - angle(60, d, 60)
    l = 180 - angle(60, d, 120) - angle(60, d, 60)
    return t > 94 or l < 54


cover(U, (100, 119.999))
d = arb(119.9995, 0.00051)
assert angle(120, d, 60) < 72 and (c(60) - c(60) * c(d)) / (s(60) * s(d)) > c(10)
assert A(-arb(1) / 4 - 3 * c(94) / 4) > 100
print("All numerical inequalities checked.")
