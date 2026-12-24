"""Avoid a large primitive element when only quadratic extensions are needed.
Expand each axis in square roots over an explicit base field. Keys are bit
masks for products of roots. Test square-class independence only for the
subgroup occurring in actual squared distances. A nonsquare certificate
for each nonidentity mask makes the retained monomials independent.
Close the Q-span under multiplication to get the field degree.
"""

from flint import fmpq_mat
from itertools import combinations
from volume_simplify import ONE
from volume_simplify import _value_in_field, _qq_eval, _syntax, _constant_keys
from srp.exact.algebraic import A
from srp.coordinates.arithmetic import constant_values, symbols_for
from srp.exact.roots import root_data
from flint import fmpq_poly as Q
import ast, itertools
from check46 import ns


def hard(tab, n):
    t = tab[n]
    if n.startswith("4.[57]"):
        # Only a, q, c, e and g are needed inside nonadditive terms.
        vs = constant_values(
            {
                "constants": [
                    c for c in t["constants"] if c["name"] in {"a", "q", "c", "e", "g"}
                ]
            },
            symbols_for(t),
            True,
        )
    else:
        vs = constant_values(t, symbols_for(t), True)
    g = (
        vs["b"]
        if n.startswith("4.[61]")
        else vs["c"]
        if n == "3.[9].3"
        else max(
            (vs[j["name"]] for j in t["constants"] if "coefficients" in j),
            key=lambda a: a.degree(),
        )
    )
    gt = g.text()
    from flint import fmpz_poly

    F = fmpz_poly(list(root_data(gt)[0]))
    f = Q(F)
    d = f.degree()
    raw = [A(1)]
    sq = [ONE]

    def inv(v):
        h, b, _ = v.xgcd(f)
        assert h == 1
        return b

    def plus(a, b, sign=1):
        c = a.copy()
        for j, x in b.items():
            c[j] = c.get(j, Q()) + sign * x
        return {j: u for j, u in c.items() if u}

    def times(a, b):
        c = {}
        for i, v in a.items():
            for j, w in b.items():
                c[i ^ j] = (c.get(i ^ j, Q()) + v * w * sq[i & j]) % f
        return {j: u for j, u in c.items() if u}

    def basis(a):
        v = _value_in_field(gt, a.text())
        if v is not None:
            return {0: v}
        aa = _value_in_field(gt, (a * a).text())
        if aa is None:
            return None
        for idx in range(1, len(sq)):
            v = _value_in_field(gt, (a * raw[idx]).text())
            if v is not None:
                return {idx: v * inv(sq[idx]) % f}
        j = len(sq)
        sq.extend([(aa * b) % f for b in sq])
        raw.extend([a * b for b in raw])
        return {j: ONE}

    V = {}

    def expr(tree):
        if isinstance(tree, ast.Name):
            return V[tree.id]
        if isinstance(tree, ast.UnaryOp):
            return plus({}, expr(tree.operand), -1)
        if isinstance(tree, ast.BinOp) and isinstance(tree.op, (ast.Add, ast.Sub)):
            return plus(
                expr(tree.left),
                expr(tree.right),
                1 if isinstance(tree.op, ast.Add) else -1,
            )
        v = basis(_qq_eval(tree, vs))
        if v is None:
            raise ValueError(ast.dump(tree))
        return v

    for name, definition in _constant_keys(t):
        if definition.startswith("PolynomialRootIndexed"):
            V[name] = basis(vs[name])
            assert set(V[name]) == {0}
        elif name in vs and _value_in_field(gt, vs[name].text()) is not None:
            V[name] = basis(vs[name])
        else:
            V[name] = expr(_syntax(definition))
    pts = [[expr(_syntax(s)) for s in v["coordinates"]] for v in t["vertices"]]
    D = []
    for a, b in combinations(pts, 2):
        z = {}
        for u, v in zip(a, b):
            delta = plus(u, v, -1)
            z = plus(z, times(delta, delta))
        D.append(z)
    masks = {0}
    for j in set(i for z in D for i in z):
        masks.update([i ^ j for i in masks])

    for j in masks - {0}:
        ns(F, sq[j])
    masks = sorted(masks)

    def row(a):
        return [a.get(j, Q())[k] for j in masks for k in range(d)]

    def elem(M, i):
        return {j: Q([M[i, r * d + k] for k in range(d)]) for r, j in enumerate(masks)}

    vals = [{0: ONE}] + D
    while True:
        R, r = fmpq_mat([row(v) for v in vals]).rref()
        if r == len(masks) * d:
            return r
        E = [elem(R, i) for i in range(r)]
        vals = E + [
            times(a, b) for a, b in itertools.combinations_with_replacement(E, 2)
        ]
        if fmpq_mat([row(v) for v in vals]).rank() == r:
            return r
