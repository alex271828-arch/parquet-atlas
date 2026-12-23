"""Necessary closure equations in squared chord lengths for triangle/square maps.

Use D(i,j)=|p_i-p_j|^2. A square a,b,c,d gives the exact relation
D(i,a)-D(i,b)+D(i,c)-D(i,d)=0 even for a label i outside the face.
Every five labels give a singular Gram matrix of four differences.
"""

from itertools import combinations
from fractions import Fraction
from collections import defaultdict
from math import lcm
from flint import fmpz_mpoly_ctx


def pair(i, j):
    return (i, j) if i < j else (j, i)


def reduce_faces(faces, order):
    idx = {v: i for i, v in enumerate(order)}
    pairs = sorted(
        combinations(sorted(order), 2), key=lambda e: sorted(map(idx.get, e), reverse=True)
    )
    table = {p: i for i, p in enumerate(pairs)}
    basis = {}

    def add(raw):
        row = defaultdict(Fraction)
        for k, a in raw:
            if not (k and k[0] == k[1]):
                row[table[k] if k else -1] += a
        row = {k: v for k, v in row.items() if v}
        while row:
            i = max(row)
            if i < 0:
                raise ArithmeticError("inconsistent chord constraints")
            a = row.pop(i)
            if i not in basis:
                basis[i] = {k: -v / a for k, v in row.items()}
                return
            for k, v in basis[i].items():
                row[k] = row.get(k, 0) + a * v
                if not row[k]:
                    del row[k]

    for f in faces:
        if len(f) not in (3, 4):
            raise ValueError("expected triangles and squares")
        for i, j in combinations(range(len(f)), 2):
            add([(pair(f[i], f[j]), 1), (None, -2 if j - i == 2 and len(f) == 4 else -1)])
    for f in faces:
        if len(f) == 4:
            for v in order:
                add([(pair(u, v), (-1) ** j) for j, u in enumerate(f)])
    free = [p for i, p in enumerate(pairs) if i not in basis]
    R = fmpz_mpoly_ctx.get(["d%d_%d" % e for e in free])
    gens = iter(R.gens())
    linear = {-1: {-1: Fraction(1)}}
    scale = 1
    for i in range(len(pairs)):
        if i not in basis:
            linear[i] = {i: Fraction(1)}
            continue
        r = defaultdict(Fraction)
        for j, v in basis[i].items():
            for k, b in linear[j].items():
                r[k] += b * v
        linear[i] = {k: v for k, v in r.items() if v}
        for v in linear[i].values():
            scale = lcm(scale, v.denominator)
    terms = {-1: R.constant(1)}
    D = {(v, v): R.constant(0) for v in order}
    for i, (a, b) in enumerate(pairs):
        if i not in basis:
            terms[i] = next(gens)
        D[a, b] = D[b, a] = sum(
            (int(v * scale) * terms[k] for k, v in linear[i].items()), R.constant(0)
        )
    return D, free


def variables(poly):
    return frozenset(i for i, d in enumerate(poly.degrees()) if d > 0)


def gram(D, labels):
    v, *other = labels
    a, b, c, d = other

    def dot(x, y):
        return D[x, v] + D[y, v] - D[x, y]

    A, B, C, H = map(lambda x: 2 * D[x, v], other)
    E, F, G, dot_bc, J, K = (dot(x, y) for x, y in combinations(other, 2))
    # Laplace expansion in the first two rows of the symmetric matrix.
    return (
        (A * B - E * E) * (C * H - K * K)
        - (A * dot_bc - E * F) * (dot_bc * H - J * K)
        + (A * J - E * G) * (dot_bc * K - J * C)
        + (E * dot_bc - B * F) * (F * H - G * K)
        - (E * J - B * G) * (F * K - G * C)
        + (F * J - G * dot_bc) ** 2
    )


def relations(faces, order, limit=3):
    D, free = reduce_faces(faces, order)
    active = {k: variables(p) for k, p in D.items()}
    positive = {str(p) for p in D.values()}
    equations = {}
    for labels in combinations(order, 5):
        involved = frozenset().union(*(active[p] for p in combinations(labels, 2)))
        if len(involved) > limit:
            continue
        q = gram(D, labels)
        if not q:
            continue
        p = 1
        for f, e in q.factor()[1]:
            if str(f) not in positive and str(-f) not in positive:
                p *= f
        if p == 1:
            continue
        equations.setdefault(str(p), (variables(p), p, labels))
    return free, list(equations.values())
