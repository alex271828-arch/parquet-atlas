"""Evaluate coordinate expressions in exact algebraic numbers or enclosing real balls."""

import ast
import operator
from fractions import Fraction
from functools import lru_cache

import mpmath as mp
import sympy as sp
from flint import arb, arb_mat, ctx, fmpq

from srp.exact.algebraic import A, arb_of
from srp.exact.roots import parse as parse_exact

_BINARY = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}


def expression(text, symbols):
    """Read integers, declared names, rational operations and square roots."""

    def visit(node):
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return sp.Integer(node.value)
        if isinstance(node, ast.Name) and node.id in symbols:
            return symbols[node.id]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = visit(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.BinOp) and type(node.op) in _BINARY:
            left, right = visit(node.left), visit(node.right)
            if isinstance(node.op, ast.Pow) and not (right.is_Rational and right.q in (1, 2)):
                raise ValueError("Expected an integer or half-integer exponent")
            return _BINARY[type(node.op)](left, right)
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "sqrt"
            and len(node.args) == 1
            and not node.keywords
        ):
            return sp.sqrt(visit(node.args[0]))
        raise ValueError(f"Unsupported coordinate expression {text!r}")

    return visit(ast.parse(text, mode="eval").body)


@lru_cache(maxsize=64)
def system(names, equations):
    """Parse once for exact substitution and denominator-free Newton iteration."""
    symbols = tuple(sp.Symbol(name) for name in names)
    variables = dict(zip(names, symbols))
    original = tuple(expression(s, variables) for s in equations)
    polys = [sp.Poly(e, *symbols, domain=sp.QQ).clear_denoms()[1].as_expr() for e in original]
    jacobian = sp.Matrix(polys).jacobian(symbols)
    return (
        original,
        sp.lambdify(symbols, polys, modules="math", cse=True),
        sp.lambdify(symbols, jacobian.tolist(), modules="math", cse=True),
    )


def symbols_for(body):
    symbols = {}
    for c in body["constants"]:
        names = c["names"] if c.get("kind") == "isolated_real_system" else [c["name"]]
        for name in names:
            if name in symbols:
                raise ValueError(f"Duplicate constant {name}")
            symbols[name] = sp.Symbol(name)
    return symbols


def _power(value, n, one):
    if n < 0:
        return one / _power(value, -n, one)
    result = one
    while n:
        if n % 2:
            result *= value
        n //= 2
        if n:
            value *= value
    return result


def evaluate(expr, values, exact=False):
    """Evaluate the rational operations, integer powers and real square roots in Atlas formulas."""

    def rational(n, d=1):
        return A(Fraction(n, d)) if exact else arb(fmpq(n, d))

    @lru_cache(maxsize=None)
    def ev(e):
        if e.is_Rational:
            return rational(int(e.p), int(e.q))
        if e.is_Symbol:
            return values[str(e)]
        if e.is_Add:
            return sum((ev(a) for a in e.args), rational(0))
        if e.is_Mul:
            value = rational(1)
            for a in e.args:
                value = value * ev(a)
            return value
        if e.is_Pow and e.exp.is_Rational and e.exp.q in (1, 2):
            base = ev(e.base)
            return _power(base.sqrt() if e.exp.q == 2 else base, int(e.exp.p), rational(1))
        raise ValueError(f"Unsupported coordinate expression {e}")

    return ev(expr)


@lru_cache(maxsize=512)
def _root_ball(coefficients, interval, precision):
    poly = sp.Poly.from_list(coefficients[::-1], sp.Symbol("x"))
    lo, hi = poly.refine_root(*map(sp.Rational, interval), eps=sp.Rational(1, 2**precision))
    return arb(fmpq(int(lo.p), int(lo.q))).union(arb(fmpq(int(hi.p), int(hi.q))))


def _box_parameters(c):
    # Approximate the zero, then use a Krawczyk inclusion test to put the exact
    # root in a narrow box inside the original, independently isolated box.
    names = c["names"]
    _, f, jac = system(tuple(names), tuple(c["equations"]))
    centers = list(map(Fraction, c["center"]))
    with mp.workdps(92):
        values = mp.matrix([mp.mpf(v.numerator) / v.denominator for v in centers])
        for _ in range(12):
            delta = mp.lu_solve(mp.matrix(jac(*values)), mp.matrix(f(*values)))
            values -= delta
            if mp.norm(delta, "inf") < mp.mpf("1e-83"):
                break
        mid = [arb(mp.nstr(x, 85)) for x in values]
    radius = arb(fmpq(1, 10**59))
    box = [x + arb(0, radius) for x in mid]
    parent_radius = arb(fmpq(c["radius"]))
    if not all(
        abs(b - arb(fmpq(str(origin)))) < parent_radius for b, origin in zip(box, centers)
    ):
        raise ArithmeticError("Refined parameter box lies outside its certificate")
    n = len(names)
    preconditioner = arb_mat(jac(*mid)).inv().mid()
    identity = arb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    error = identity - preconditioner * arb_mat(jac(*box))
    correction = preconditioner * arb_mat([[y] for y in f(*mid)])
    for i in range(n):
        norm = sum(abs(error[i, j]) for j in range(n))
        if not (norm < 1 and abs(correction[i, 0]) + norm * radius < radius):
            raise ArithmeticError("Could not certify the narrow parameter box")
    return dict(zip(names, box))


def constant_values(body, symbols, exact=False):
    values = {}
    for c in body["constants"]:
        kind = c.get("kind")
        if kind == "isolated_real_system":
            if exact:
                raise ValueError("Jointly isolated parameters have no individual root encoding")
            values.update(_box_parameters(c))
        elif kind == "root":
            coeffs = tuple(map(int, c["coefficients"]))
            # Very high degrees may carry only the indexed root. For those
            # the audit encloses the specified conjugate directly with Arb.
            if exact or "isolating_interval" not in c:
                encoded = ", ".join(map(str, coeffs))
                v = parse_exact(
                    f"PolynomialRootIndexed(List({encoded}), {c['flint_root_index']})"
                )
                if not exact:
                    v = arb_of(v)
            else:
                v = _root_ball(coeffs, tuple(c["isolating_interval"]), ctx.prec)
            values[c["name"]] = v
        elif kind is None:
            values[c["name"]] = evaluate(expression(c["expression"], symbols), values, exact)
        else:
            raise ValueError(f"Unknown constant kind {kind!r}")
    return values


def scalar_reader(symbols, constants, *, exact):
    """Evaluate each distinct cell once, keeping named constants in their original field."""

    @lru_cache(None)
    def scalar(text):
        if text in constants:
            return constants[text]
        if text.startswith("-") and text[1:] in constants:
            return -constants[text[1:]]
        return evaluate(expression(text, symbols), constants, exact)

    return scalar
