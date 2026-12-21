"""Exact greedy propagation, including two separated sides of a pentagon."""

from functools import cache
from itertools import combinations
from pathlib import Path
import sys

import metric
from metric import I, O, C, S, cross, dot, positive, root, need, ident, pool, polygon


def apex(p, q, x, y, orientation):
    """Unit vector v with p.v = x, q.v = y, sign det(p,q,v) = orientation."""
    g = dot(p, q)
    d = 1 - g * g
    need(positive(d))
    a, b = (x - g * y) / d, (y - g * x) / d
    t = orientation * root((1 - a * x - b * y) / d)
    return tuple(a * u + b * v + t * w for u, v, w in zip(p, q, cross(p, q)))


@cache
def separated(w, first, third):
    """Build the polar pentagon in the order 0,2,4,1,3."""
    c = [C[j] for j in w]
    s = [S[j] for j in w]
    x = c[0] * c[1] - s[0] * s[1] * pool[first]
    y = c[2] * c[3] - s[2] * s[3] * pool[third]
    u = (I, O, O)
    v = (x, root(1 - x * x), O)
    r = apex(u, v, c[4], y, 1)
    a = [u, apex(u, v, c[0], c[1], -1), v, apex(v, r, c[2], c[3], -1), r]
    need(all(positive(dot(cross(h, i), j)) for h, i, j in combinations(a, 3)))
    z = tuple(
        ident(
            (c[i] * c[(i + 1) % 5] - dot(a[i], a[(i + 2) % 5]))
            / (s[i] * s[(i + 1) % 5])
        )
        for i in range(5)
    )
    need((z[0], z[2]) == (first, third))
    need(z == polygon(w, first, z[4]))
    return z


def rotate(w, i):
    return w[i:] + w[:i]


def step(e, vals):
    """Return rotation and offset of second known side, or None at a stall."""
    if len(e) == 3:
        return 0, 0
    for i, d in enumerate(e):
        if d in vals and (len(e) == 4 or e[i - 1] in vals):
            return i, 0 if len(e) == 4 else -1
    if len(e) == 5:
        for i, d in enumerate(e):
            if d in vals and e[(i + 2) % 5] in vals:
                return i, 2


def propagate(links, output=None, trace=None):
    """Drop-in extension of metric.propagate. Only success proves existence."""
    vals = {}
    rest = list(enumerate(links))
    while rest:
        todo = []
        for h, (w, e) in rest:
            plan = step(e, vals)
            if plan is None:
                todo.append((h, (w, e)))
                continue
            i, offset = plan
            if trace is not None:
                trace.append([h, i, offset])
            w, e = rotate(w, i), rotate(e, i)
            if len(w) == 3:
                z = polygon(w)
            elif len(w) == 4:
                z = polygon(w, vals[e[0]])
            elif offset == -1:
                z = polygon(w, vals[e[0]], vals[e[-1]])
            else:
                z = separated(w, vals[e[0]], vals[e[2]])
            for d, x in zip(e, z):
                need(vals.setdefault(d, x) == x)
        if len(rest) == len(todo):
            return False
        rest = todo
    if output is not None:
        output.update({e: pool[i] for e, i in vals.items()})
    return True


def exercise(links):
    vals = {}
    assert propagate(links, vals)
    count = 0
    for w, e in links:
        if len(w) == 5:
            z = tuple(ident(vals[d]) for d in e)
            for t in range(5):
                p = rotate(z, t)
                assert separated(rotate(w, t), p[0], p[2]) == p
                count += 1
    return count
