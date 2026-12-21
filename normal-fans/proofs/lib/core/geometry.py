"""Exact transfer and endpoint tests for triangles and quadrilaterals."""
from flint.types._gr import gr_real_qqbar_ctx

R = gr_real_qqbar_ctx.new()
one = R(1)
x = {
    3: -one / 2,
    4: R(0),
    5: (R(5).sqrt() - 1) / 4,
    6: one / 2,
    8: R(2).sqrt() / 2,
    10: (1 + R(5).sqrt()) / 4,
    12: R(3).sqrt() / 2,
}
s = {k: (1 - v * v).sqrt() for k, v in x.items()}


def pos(z):
    return z.sgn() == 1


def inside(z):
    return pos(1 - z * z)


def trans(t, z, x=x, s=s, inside=inside, pos=pos):
    a, b, c, d = t
    g = x[a] * x[b] - s[a] * s[b] * z
    if not inside(g):
        return
    o = (x[c] * x[d] - g) / (s[c] * s[d])
    if not inside(o):
        return
    h = (1 - g * g).sqrt()

    def at(a, b, c, d):
        u = (x[b] * g - x[a]) / (s[b] * h)
        v = (x[c] * g - x[d]) / (s[c] * h)
        if not pos(u + v) or not inside(u) or not inside(v):
            return
        return ((1 - u * u) * (1 - v * v)).sqrt() - u * v

    p = at(a, b, c, d)
    q = at(b, a, d, c)
    if p is None or q is None:
        return
    return (z, p, o, q)


def syms(t):
    for v in [t, t[::-1]]:
        for i in range(len(v)):
            yield v[i:] + v[:i]


def tri(w):
    return tuple(
        (x[a] * x[b] + x[c]) / (s[a] * s[b])
        for a, b, c in [w, w[1:] + w[:1], w[2:] + w[:2]]
    )
