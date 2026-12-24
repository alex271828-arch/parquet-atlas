"""In the 11-gon pass, s sqrt(2) generates a degree-10 field.
Scale the second axis by 1/R so both horizontal coordinates lie in
this field. Account for R^2 in the metric. Find a single primitive
squared distance in each table by the rank of its powers.
"""

from itertools import combinations
from functools import lru_cache
import sympy as sp
from flint import fmpq_mat
from volume_simplify import ONE
from volume_simplify import _evaluate_volume, _value_in_field
from srp.exact.roots import root_data
from srp.exact.algebraic import A
from srp.coordinates.arithmetic import constant_values, symbols_for
from flint import fmpq_poly as Q


def rings(group):
    # In this frame divide the second component by R. R^2 =1/(4(1-q^2)).
    t = next(iter(group.values()))
    sym = symbols_for(t)
    cs = constant_values(t, sym, True)
    theta = cs["s"] * A(2).sqrt()
    F = Q(list(root_data(theta.text())[0]))
    assert F.degree() == 10
    q = _value_in_field(theta.text(), cs["q"].text())
    T = Q([0, 1])
    assert 2 * (1 - q * q) % F == T * T
    vals = {"q": q, "R": ONE, "a": q + T, "b": q - T}
    h, R2, _ = (2 * T * T).xgcd(F)
    assert h == 1
    syms = {
        k: sp.Symbol(k)
        for k in ("q", "R", "a", "b", "c1", "c2", "c3", "c4", "c5", "d3", "d4", "d5")
    }

    @lru_cache(None)
    def val(e):
        return _evaluate_volume(sp.sympify(e, locals=syms), vals, F)

    assert [c["expression"] for c in t["constants"][1:3]] == [
        "sqrt(1 - q**2)",
        "1/(2*s)",
    ]
    for j, c in enumerate(t["constants"][3:11]):
        if j < 5:
            assert c["name"] == "c" + str(j + 1)
            assert c["expression"] == (
                "R*q"
                if j == 0
                else ("2*q*c1 - R" if j == 1 else f"2*q*c{j} - c{j - 1}")
            )
        else:
            assert c["name"].startswith("d") and sp.sympify(
                c["expression"], locals=syms
            ).free_symbols.issubset({syms[n] for n in ["q", "d3", "d4", "d5"]})
        vals[c["name"]] = val(c["expression"])

    @lru_cache(None)
    def primitive(coeffs):
        x = Q(list(coeffs))
        if x.degree() <= 0:
            return False
        pw = [ONE]
        for _ in range(9):
            pw.append(pw[-1] * x % F)
        return fmpq_mat([[p[i] for i in range(10)] for p in pw]).rank() == 10

    for n, b in group.items():
        assert b["constants"][:11] == t["constants"][:11]
        assert all(
            (c["name"], c["expression"])
            in (("a", "q + s*sqrt(2)"), ("b", "q - s*sqrt(2)"))
            for c in b["constants"][11:]
        )
        pts = []
        for v in b["vertices"]:
            a, y, z = v["coordinates"]
            assert all(s not in a for s in ("R", "c")) and z in ("0", "-1/2", "1/2")
            factors = y.lstrip("-").split("*")
            assert factors[-1] in ("R", "c1", "c2", "c3", "c4", "c5") and factors[
                :-1
            ] in ([], ["a"], ["b"])
            pts.append((val(a), val(y), val(z)))
        assert any(
            primitive(
                tuple((((u - x) ** 2 + R2 * (v - y) ** 2 + (w - z) ** 2) % F).coeffs())
            )
            for (u, v, w), (x, y, z) in combinations(pts, 2)
        )
    return {n: 10 for n in group}
