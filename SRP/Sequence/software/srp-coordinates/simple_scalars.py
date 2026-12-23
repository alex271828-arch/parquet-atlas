"""Verified short expressions for FLINT real algebraic numbers in the SRP Atlas.

describe_values returns one description per distinct input (keyed by its original
text). Polynomial coefficients in a fallback have ascending powers, and the index
is FLINT's one-based PolynomialRootIndexed index, including its ordering convention.
"""

import ast
import ctypes
from fractions import Fraction
from functools import lru_cache
import operator
import re
import sys

import sympy as sp

from exact_runtime import A, parse_exact


ROOT = re.compile(r"PolynomialRootIndexed\(List\(([-\d, ]+)\),\s*(\d+)\)")
COMMON_RADICANDS = (2, 3, 5, 6, 10, 15, 30)


@lru_cache(maxsize=8192)
def _root_data(text):
    match = ROOT.fullmatch(text)
    if not match:
        raise ValueError(f"Expected a canonical FLINT indexed root, got {text}")
    return tuple(map(int, match[1].split(","))), int(match[2])


def _mean_trace(value):
    """Trace divided by degree, invariant under extending the ambient field."""
    coefficients, _ = _root_data(value.text())
    return Fraction(-coefficients[-2], (len(coefficients) - 1) * coefficients[-1])


@lru_cache(maxsize=1)
def _formula_api():
    # Bind the function on the very same library that owns A's opaque pointers.
    backend = sys.modules[A.__module__]
    function = backend.bind(
        "qqbar_get_fexpr_formula", [backend.ptr, backend.ptr, ctypes.c_ulong], ctypes.c_int
    )
    return backend, function


def _formula_term(node):
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return sp.Integer(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_formula_term(node.operand)
    if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Name) or node.keywords:
        raise ValueError("Unsupported FLINT formula node")
    operations = {
        "Add": sp.Add, "Sub": operator.sub, "Mul": sp.Mul, "Div": operator.truediv,
        "Neg": operator.neg, "Pos": operator.pos, "Sqrt": sp.sqrt, "Pow": sp.Pow,
    }
    if node.func.id not in operations:
        raise ValueError("Formula is outside the real square-root language")
    return operations[node.func.id](*(_formula_term(arg) for arg in node.args))


def _native_radical(value):
    backend, formula = _formula_api()
    expression = backend.expr_alloc(1)
    try:
        # QUADRATICS | DEPRESSION | DEFLATION | SEPARATION. In particular avoid
        # complex intermediate Cardano terms and cyclotomic expansions.
        if not formula(expression, value.p, 2 | 64 | 128 | 256):
            return None
        buffer = backend.expr_str(expression)
        try:
            text = ctypes.string_at(buffer).decode("ascii")
        finally:
            backend.free(buffer)
    finally:
        backend.expr_clear(expression, 1)
    try:
        return _formula_term(ast.parse(text, mode="eval").body)
    except ValueError:
        return None


@lru_cache(maxsize=512)
def _integer_root(n):
    return A(n).sqrt()


def _multiquadratic(value):
    """Project onto the rational span of the common real square roots.

    In a multiquadratic extension the distinct squarefree radicals are orthogonal
    under normalized trace. The final equality test applies to every input,
    including inputs outside that extension.
    """
    constant = _mean_trace(value)
    result = sp.Rational(constant)
    reconstructed = A(constant)
    for d in COMMON_RADICANDS:
        root = _integer_root(d)
        coefficient = _mean_trace(value * root) / d
        if coefficient:
            result += sp.Rational(coefficient) * sp.sqrt(d)
            reconstructed = reconstructed + root * coefficient
    return result if reconstructed == value else None


@lru_cache(maxsize=8192)
def _evaluate(expr):
    """Evaluate the *displayed* square-root expression back in exact qqbar."""
    if expr.is_Rational:
        return A(Fraction(int(expr.p), int(expr.q)))
    if expr.is_Add:
        return sum((_evaluate(e) for e in expr.args), A(0))
    if expr.is_Mul:
        value = A(1)
        for e in expr.args:
            value = value * _evaluate(e)
        return value
    if expr.is_Pow:
        base, exponent = expr.args
        if not exponent.is_Rational or exponent.q not in (1, 2):
            raise ValueError("Only real square roots and integer powers are emitted")
        value = _evaluate(base)
        if exponent.q == 2:
            value = value.sqrt()
        power = abs(int(exponent.p))
        result = A(1)
        while power:
            if power & 1:
                result = result * value
            power >>= 1
            if power:
                value = value * value
        return A(1) / result if exponent.p < 0 else result
    raise ValueError("Unrecognized algebraic operation")


def _score(expr):
    return len(str(expr)), int(sp.count_ops(expr))


@lru_cache(maxsize=8192)
def _quartic_radicals(coefficients):
    """Factor a depressed quartic over a real quadratic field when possible."""
    variable = sp.Symbol("t")
    poly = sp.Poly.from_list(list(reversed(coefficients)), variable, domain=sp.QQ).monic()
    translation = -poly.nth(3) / 4
    depressed = poly.shift(translation)
    p, q, r = (depressed.nth(i) for i in (2, 1, 0))
    if not q:
        return ()
    # (t²+s*t+u)(t²-s*t+v) gives a cubic resolvent in m=s².
    resolvent = sp.Poly.from_list([1, 2*p, p*p-4*r, -q*q], variable, domain=sp.QQ)
    result = []
    for m in resolvent.ground_roots():
        if m <= 0:
            continue
        s = sp.sqrt(m)
        for b in (s, -s):
            c = (p + m - q/b) / 2
            discriminant = m - 4*c
            if discriminant.is_negative:
                continue
            for sign in (-1, 1):
                result.append(translation + (-b + sign*sp.sqrt(discriminant))/2)
    return tuple(result)


@lru_cache(maxsize=8192)
def _simplify(canonical):
    coefficients, _ = _root_data(canonical)
    degree = len(coefficients) - 1
    if degree == 1:
        return sp.Rational(-coefficients[0], coefficients[1])
    # Efficient recognition of expressions made from the regular face fields.
    # Larger general algebraic extensions retain their exact indexed encoding.
    if degree not in (2, 4, 8, 16):
        return None
    value = parse_exact(canonical)
    candidates = []
    direct = _native_radical(value)
    if direct is not None:
        candidates.append(direct)
    if degree == 4:
        candidates.extend(_quartic_radicals(coefficients))
    if degree in (4, 8):
        expansion = _multiquadratic(value)
        if expansion is not None:
            candidates.append(expansion)
    if degree >= 4:
        # A translated square root has a defining polynomial even about the
        # translation. This test also avoids squaring unrelated algebraic values.
        shift = _mean_trace(value)
        centered = sp.Poly.from_list(
            list(reversed(coefficients)), gens=sp.Symbol("x"), domain=sp.QQ
        ).shift(sp.Rational(shift))
        if all(monomial[0] % 2 == 0 for monomial in centered.monoms()):
            remainder = value - A(shift)
            square = remainder * remainder
            if square.degree() < degree:
                inner = _simplify(square.text())
                if inner is not None:
                    candidates.append(sp.Rational(shift) + remainder.sign() * sp.sqrt(inner))
    candidates.extend(sp.factor_terms(expr) for expr in tuple(candidates))
    for expr in sorted(set(candidates), key=lambda expr: (_score(expr), str(expr))):
        try:
            if _evaluate(expr) == value:
                return expr
        except ValueError:
            continue
    return None


@lru_cache(maxsize=512)
def _real_intervals(coefficients):
    # Square-free minimal polynomials over QQ have disjoint rational isolators.
    poly = sp.Poly.from_list(list(reversed(coefficients)), gens=sp.Symbol("t"))
    return [tuple(Fraction(int(v.p), int(v.q)) for v in pair) for pair, _ in poly.intervals()]


def describe_values(values):
    """Map each original string or exact value's canonical text to its description."""
    descriptions = {}
    for raw in values:
        text = raw if isinstance(raw, str) else raw.text()
        if text in descriptions:
            continue
        value = parse_exact(text) if isinstance(raw, str) else raw
        canonical = value.text()
        expr = _simplify(canonical)
        if expr is not None:
            descriptions[text] = {
                "kind": "rational" if expr.is_Rational else "radical",
                "expression": str(expr),
            }
        else:
            coefficients, index = _root_data(canonical)
            descriptions[text] = {
                "kind": "algebraic_root",
                "expression": canonical,
                "coefficients": list(coefficients),
                "flint_root_index": index,
            }
            # An exact isolator is convenient in systems with a different root
            # ordering. Use qqbar inequalities to associate it to this element.
            if len(coefficients) <= 65:
                pair = next((a, b) for a, b in _real_intervals(coefficients)
                            if (value - A(a)).sign() > 0 and (A(b) - value).sign() > 0)
                descriptions[text]["isolating_interval"] = list(map(str, pair))
    return descriptions
