"""Choose short exact formulas for the magnitudes in one coordinate frame.

First try rational and radical expressions for each magnitude. Then name
constants in dependency order, trying short identities, unit-edge equations
and relations in an existing number field before adding another root.
Floating-point approximations only suggest candidates.
"""

import ast
import math
import operator
from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

import mpmath
import sympy as sp
from flint import fmpq, fmpq_poly

from srp.exact.algebraic import A, formula, midpoint
from srp.exact.field import express
from srp.exact.roots import parse as parse_exact
from srp.exact.roots import root_data

from .arithmetic import evaluate

COMMON_RADICANDS = (2, 3, 5, 6, 10, 15, 30)
FLINT_OPERATIONS = {
    "Add": sp.Add,
    "Sub": operator.sub,
    "Mul": sp.Mul,
    "Div": operator.truediv,
    "Neg": operator.neg,
    "Pos": operator.pos,
    "Sqrt": sp.sqrt,
    "Pow": sp.Pow,
}


def _mean_trace(value):
    """Trace divided by degree, invariant under extending the ambient field."""
    coefficients, _ = root_data(value.text())
    return Fraction(-coefficients[-2], (len(coefficients) - 1) * coefficients[-1])


def _formula_term(node):
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return sp.Integer(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_formula_term(node.operand)
    if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Name) or node.keywords:
        raise ValueError("Unsupported FLINT formula node")
    if node.func.id not in FLINT_OPERATIONS:
        raise ValueError("Formula is outside the real square-root language")
    return FLINT_OPERATIONS[node.func.id](*(_formula_term(arg) for arg in node.args))


def _native_radical(value):
    # QUADRATICS | DEPRESSION | DEFLATION | SEPARATION.
    text = formula(value, 2 | 64 | 128 | 256)
    if text is None:
        return None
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


def _radical_score(expr):
    text = str(expr)
    return len(text), int(sp.count_ops(expr)), text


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
    resolvent = sp.Poly.from_list([1, 2 * p, p * p - 4 * r, -q * q], variable, domain=sp.QQ)
    result = []
    for m in resolvent.ground_roots():
        if m <= 0:
            continue
        s = sp.sqrt(m)
        for b in (s, -s):
            c = (p + m - q / b) / 2
            discriminant = m - 4 * c
            if discriminant.is_negative:
                continue
            for sign in (-1, 1):
                result.append(translation + (-b + sign * sp.sqrt(discriminant)) / 2)
    return tuple(result)


@lru_cache(maxsize=8192)
def _simplify(canonical):
    coefficients, _ = root_data(canonical)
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
    for expr in sorted(set(candidates), key=_radical_score):
        try:
            if evaluate(expr, {}, exact=True) == value:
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
    """Describe distinct exact scalars, keyed by their canonical FLINT encodings."""
    descriptions = {}
    for value in values:
        text = value.text()
        if text in descriptions:
            continue
        expr = _simplify(text)
        if expr is not None:
            descriptions[text] = {
                "kind": "rational" if expr.is_Rational else "radical",
                "expression": str(expr),
            }
        else:
            coefficients, index = root_data(text)
            descriptions[text] = {
                "kind": "algebraic_root",
                "expression": text,
                "coefficients": list(coefficients),
                "flint_root_index": index,
            }
            # An exact isolator is convenient in systems with a different root
            # ordering. Use qqbar inequalities to associate it to this element.
            if len(coefficients) <= 65:
                pair = next(
                    (a, b)
                    for a, b in _real_intervals(coefficients)
                    if (value - A(a)).sign() > 0 and (A(b) - value).sign() > 0
                )
                descriptions[text]["isolating_interval"] = list(map(str, pair))
    return descriptions


# Small rational slopes and offsets for relations between two magnitudes.
SLOPES = tuple(
    (q, float(q))
    for text in "1 1/2 2 1/4 4 1/3 3 2/3 3/2 3/4 4/3 1/8 1/6 1/12 1/16 5/4 5/2".split()
    for q in (Fraction(text), -Fraction(text))
)
OFFSETS = sorted(
    {
        Fraction(n, d)
        for d in (1, 2, 3, 4, 6, 8, 12, 16)
        for n in range(-min(5 * d, 32), min(5 * d, 32) + 1)
    }
)
FLOAT_OFFSETS = [float(r) for r in OFFSETS]


def _cost(text):
    return len(text.replace(" ", "")) + 2 * text.count("sqrt")


def _near(a, b):
    return abs(a - b) < 2e-11 * max(1.0, abs(a), abs(b))


def _offset(number):
    i = bisect_left(FLOAT_OFFSETS, number)
    for j in (i, i - 1):
        if 0 <= j < len(OFFSETS) and _near(number, FLOAT_OFFSETS[j]):
            return OFFSETS[j]
    return None


@dataclass(frozen=True)
class Named:
    symbol: sp.Symbol
    value: A
    number: float
    degree: int


def _render(expr):
    factored = sp.factor_terms(expr)
    return min((str(expr), str(factored)), key=lambda s: (_cost(s), s))


def _edge_recipes(normalized, edges):
    """Use signed magnitude keys to collect distinct unit-edge equations."""
    recipes = defaultdict(set)
    for i, j in edges:
        differences = []
        for si, sj in zip(normalized[i], normalized[j]):
            coefficients = Counter()
            coefficients[si[1]] += si[0]
            coefficients[sj[1]] -= sj[0]
            differences.append(tuple(sorted((key, n) for key, n in coefficients.items() if n)))
        for axis, difference in enumerate(differences):
            for target, multiplier in difference:
                other = tuple((key, n) for key, n in difference if key != target)
                sides = tuple(sorted(d for k, d in enumerate(differences) if k != axis))
                if all(key != target for side in sides for key, n in side):
                    recipes[target].add((multiplier, other, sides))
    return recipes


def _edge_expression(target, recipes, symbols, values, numbers, existing, verified):
    def linear(terms, table, zero):
        return sum((table[key] * n for key, n in terms), zero)

    proposed = []
    for multiplier, other, sides in recipes:
        if any(key not in symbols for terms in (other, *sides) for key, n in terms):
            continue
        transverse = [linear(terms, symbols, 0) for terms in sides]
        approximate = numbers[target] * multiplier + linear(other, numbers, 0.0)
        sign = 1 if approximate > 0 else -1
        expression = (
            sign * sp.sqrt(1 - sum(x * x for x in transverse)) - linear(other, symbols, 0)
        ) / sp.Integer(multiplier)
        text = str(expression)
        if existing is None or _cost(text) < _cost(existing):
            proposed.append((_cost(text), text, other, sides, multiplier, sign))
    for _, text, other, sides, multiplier, sign in sorted(proposed):
        key = (target, multiplier, other, sides, sign)
        if key not in verified:
            delta = values[target] * multiplier + linear(other, values, A(0))
            sides_exact = [linear(side, values, A(0)) for side in sides]
            # Compare one square with the complementary sum. Adding all three
            # first can create an unnecessarily large intermediate compositum.
            squares = sorted((x * x for x in (delta, *sides_exact)), key=lambda x: x.degree())
            verified[key] = delta.sign() == sign and squares[0] + squares[1] == 1 - squares[2]
        if verified[key]:
            return text
    return existing


def _linear_relations(value, number, parent):
    """Propose short affine relations and check them by exact arithmetic."""
    z, t = parent.value, parent.number
    for ypower, xpower in ((1, 1), (2, 1), (2, 2), (1, 2)):
        y, x = number**ypower, t**xpower
        for slope, coefficient in SLOPES:
            offset = _offset(y - coefficient * x)
            if offset is None:
                continue
            lhs = value if ypower == 1 else value * value
            rhs = z if xpower == 1 else z * z
            if lhs != rhs * slope + offset:
                continue
            expr = sp.Rational(slope) * parent.symbol**xpower + sp.Rational(offset)
            if ypower == 2:
                expr = sp.sqrt(expr)
            yield _render(expr)


def _products(value, number, parents):
    for left, right in combinations(parents, 2):
        a, b = left.number, right.number
        if not a or not b:
            continue
        for approximate, mode in ((a * b, "multiply"), (a / b, "divide"), (b / a, "reverse")):
            if not approximate:
                continue
            ratio = _offset(number / approximate)
            if ratio is None or ratio <= 0:
                continue
            if mode == "multiply":
                base, expr = left.value * right.value, left.symbol * right.symbol
            elif mode == "divide":
                base, expr = left.value / right.value, left.symbol / right.symbol
            else:
                base, expr = right.value / left.value, right.symbol / left.symbol
            if base * ratio == value:
                yield _render(sp.Rational(ratio) * expr)


@lru_cache(maxsize=512)
def _decimal(canonical):
    return midpoint(parse_exact(canonical), 320, 82)


def _polynomial(coefficients, generator):
    value = A(0)
    for c in reversed(coefficients):
        value = value * generator + c
    return value


@lru_cache(maxsize=512)
def _field_coefficients(generator_text, target_text):
    """Seek one short polynomial over Q in a generator, then prove the equality."""
    generator, target = parse_exact(generator_text), parse_exact(target_text)
    degree = generator.degree()
    if degree > 6:
        # A small coefficient budget favors short names for the printed tables.
        f = express(generator, target, bits=40, precision=64 + 32 * degree)
        return None if f is None else tuple(Fraction(str(c)) for c in f)
    ctx = mpmath.mp.clone()
    ctx.dps = 78
    q, x = ctx.mpf(_decimal(generator_text)), ctx.mpf(_decimal(target_text))
    relation = ctx.pslq(
        [q**k for k in range(degree)] + [x], tol=ctx.mpf("1e-61"), maxcoeff=128, maxsteps=128
    )
    if not relation or not relation[-1]:
        return None
    coeffs = tuple(Fraction(-c, relation[-1]) for c in relation[:-1])
    return coeffs if _polynomial(coeffs, generator) == target else None


@lru_cache(maxsize=512)
def _rational_function(generator_text, target_text):
    """Propose a small rational function in a high-degree generator."""
    generator, target = parse_exact(generator_text), parse_exact(target_text)
    ctx = mpmath.mp.clone()
    ctx.dps = 78
    q, x = ctx.mpf(_decimal(generator_text)), ctx.mpf(_decimal(target_text))
    for order in (1, 2, 3):
        powers = [q**k for k in range(order + 1)]
        relation = ctx.pslq(
            powers + [x * u for u in powers], tol=ctx.mpf("1e-60"), maxcoeff=128, maxsteps=175
        )
        if not relation:
            continue
        numerator = tuple(-int(c) for c in relation[: order + 1])
        denominator = tuple(int(c) for c in relation[order + 1 :])
        d = _polynomial(denominator, generator)
        if d and d * target == _polynomial(numerator, generator):
            return numerator, denominator
    return None


@lru_cache(maxsize=512)
def _short_quotients(generator_text, coefficients):
    """Rational reconstruction in Q[t]/(m), using exact Euclidean remainders."""
    m, _ = root_data(generator_text)
    p = fmpq_poly(list(m))
    r = fmpq_poly([fmpq(c.numerator, c.denominator) for c in coefficients])
    a, b = fmpq_poly(), fmpq_poly([1])
    choices = []
    while r:
        # The invariant r == b*f mod m gives a valid representation r(q)/b(q)
        # because deg(b)<deg(m) and m is the minimal polynomial of q.
        n, d = r.coeffs(), b.coeffs()
        common = math.lcm(*(int(c.q) for c in n + d))
        integers = [int(c.p) * (common // int(c.q)) for c in n + d]
        factor = math.gcd(*integers) * (1 if d[-1] > 0 else -1)
        integers = [c // factor for c in integers]
        weight = sum(3 + len(str(c)) for c in integers if c)
        choices.append((weight, tuple(integers[: len(n)]), tuple(integers[len(n) :])))
        quotient, rem = divmod(p, r)
        p, r = r, rem
        a, b = b, a - quotient * b
    return [pair[1:] for pair in sorted(choices)[:2]]


def _simple_expression(value, number, description, parents):
    options = []
    if description["kind"] != "algebraic_root":
        options.append(description["expression"])
    for parent in parents:
        options.extend(_linear_relations(value, number, parent))
    options.extend(_products(value, number, parents))
    return min(options, key=lambda s: (_cost(s), s), default=None)


def _quotient(symbol, relation, square):
    n, d = (sum(sp.Rational(c) * symbol**i for i, c in enumerate(part)) for part in relation)
    return _render(sp.sqrt(n / d) if square else n / d)


def _field_expression(value, description, parents, extended):
    """Try to express a positive magnitude or its square in a named field."""
    generators = list(parents[:4])
    if extended:
        # Keep the first generator of each additional extension degree.
        degrees = {p.degree for p in generators}
        for parent in parents[4:]:
            if parent.degree not in degrees:
                generators.append(parent)
                degrees.add(parent.degree)

    # Large power-basis coefficients can obscure a simpler isolated root.
    limit = max(100, len(str(description["coefficients"])))
    options = []
    squared = None
    for parent in generators:
        if not 3 <= parent.degree <= (32 if extended else 6):
            continue
        generator = parent.value.text()
        if squared is None:
            squared = value * value
        for square, target in ((False, value), (True, squared)):
            if parent.degree % target.degree():
                continue
            if parent.degree > 6:
                relation = _rational_function(generator, target.text())
                if relation:
                    options.append(_quotient(parent.symbol, relation, square))
                    continue
            coeffs = _field_coefficients(generator, target.text())
            if not coeffs:
                continue
            choices = (
                _short_quotients(generator, coeffs) if parent.degree > 6 else [(coeffs, (1,))]
            )
            for relation in choices:
                expr = _quotient(parent.symbol, relation, square)
                if _cost(expr) < limit:
                    options.append(expr)
    return min(options, key=lambda s: (_cost(s), s), default=None)


def _root_size(description):
    coefficients = description.get("coefficients", [])
    return (len(coefficients), sum(n.bit_length() for n in coefficients))


def _symbol(index):
    # Skip q, which is reserved for a primitive algebraic quantity.
    names = "abcdefghijklmnoprstuvwxyz"
    return names[index] if index < len(names) else "a" + str(index + 1)


def _magnitudes(rows):
    """Separate signs from canonical magnitude keys to share equal constants."""
    values = {}
    normalized = []
    uses = Counter()
    for row in rows:
        line = []
        for value in row:
            sign = value.sign()
            magnitude = -value if sign < 0 else value
            key = magnitude.text()
            values[key] = magnitude
            uses[key] += 1
            line.append((sign, key))
        normalized.append(line)
    return values, normalized, uses


def _order(values, descriptions, uses):
    """Name low-degree magnitudes first, inserting a simpler generator if possible."""
    pending = sorted(
        (k for k in values if descriptions[k]["kind"] != "rational"),
        key=lambda k: (
            values[k].degree(),
            _root_size(descriptions[k]),
            _cost(descriptions[k]["expression"]),
            -uses[k],
            k,
        ),
    )
    # A squared coordinate can provide a generator of smaller degree than
    # every root that still needs a defining polynomial.
    roots = [values[k] for k in pending if descriptions[k]["kind"] == "algebraic_root"]
    if not roots or roots[0].degree() <= 3:
        return pending
    degree_limit = roots[0].degree()
    auxiliary = []
    for value in roots:
        if value.degree() > 16:
            break
        square = value * value
        if 3 <= square.degree() < degree_limit and square.text() not in values:
            d = describe_values([square])[square.text()]
            if d["kind"] == "algebraic_root":
                auxiliary.append((_root_size(d), square.text(), square, d))
    if auxiliary:
        _, key, generator, d = min(auxiliary, key=lambda x: x[:2])
        values[key], descriptions[key] = generator, d
        pending.insert(0, key)
    return pending


def present(rows, edges=()):
    """Return coordinate strings, dependency-ordered constant definitions, and a score."""
    values, normalized, uses = _magnitudes(rows)
    descriptions = describe_values(values.values())
    pending = _order(values, descriptions, uses)
    numbers = {k: float(v) for k, v in values.items()}
    names = {k: d["expression"] for k, d in descriptions.items() if d["kind"] == "rational"}
    edge_recipes = _edge_recipes(normalized, edges)
    known_symbols = {key: sp.Rational(text) for key, text in names.items()}

    constants, parents = [], []
    has_q = False
    simple_index = 0
    score = 0
    verified_edges = {}
    while pending:
        eligible = parents if len(parents) <= 12 else parents[:6] + parents[-6:]
        # For a small collection try the readily derivable quantities before
        # adding an independent root. This avoids ordering a quotient before
        # the simpler generator it needs.
        count = 6 if len(pending) <= 12 and parents else 1
        alternatives = []
        for i, key in enumerate(pending[:count]):
            expr = _simple_expression(values[key], numbers[key], descriptions[key], eligible)
            expr = _edge_expression(
                key, edge_recipes[key], known_symbols, values, numbers, expr, verified_edges
            )
            alternatives.append((expr is None, _cost(expr) if expr else i, i, expr))
        _, _, idx, expr = min(alternatives)
        key = pending.pop(idx)
        value, d = values[key], descriptions[key]
        if expr is None and len(values) <= 64:
            expr = _field_expression(value, d, eligible, extended=len(values) <= 24)
        if expr is None and not has_q:
            name = "q"
            has_q = True
        else:
            name = _symbol(simple_index)
            simple_index += 1
        names[key] = name
        # Only nonzero magnitudes are named, so e.g. sqrt(a**2/4) can be a/2.
        known_symbols[key] = sp.Symbol(name, positive=True)
        if expr is None:
            root = {
                k: d[k]
                for k in ("coefficients", "flint_root_index", "isolating_interval")
                if k in d
            }
            constants.append(dict(name=name, kind="root", approximate=numbers[key], **root))
            n, bits = _root_size(d)
            score += 22 + 4 * n + bits / 4
        else:
            constants.append(dict(name=name, expression=expr))
            score += 5 + _cost(expr)
        parents.append(Named(known_symbols[key], value, numbers[key], value.degree()))
    coordinates = [
        [("-" if sign < 0 else "") + names[key] for sign, key in row] for row in normalized
    ]
    score += sum(_cost(s) for row in coordinates for s in row) / 8
    return dict(coordinates=coordinates, constants=constants, score=score)
