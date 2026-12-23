"""Express labeled coordinate rows using short, exactly verified shared constants."""

from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import ctypes
import math
import re
import sys

import mpmath
import sympy as sp
from flint import fmpq, fmpq_poly

from exact_runtime import A, parse_exact
from simple_scalars import _root_data, describe_values


SLOPES = tuple(dict.fromkeys(Fraction(s * n, d) for n, d in
               ((1, 1), (1, 2), (2, 1), (1, 4), (4, 1), (1, 3), (3, 1),
                (2, 3), (3, 2), (3, 4), (4, 3), (1, 8), (1, 6), (1, 12),
                (1, 16), (5, 4), (5, 2)) for s in (1, -1)))
OFFSETS = sorted({Fraction(n, d) for d in (1, 2, 3, 4, 6, 8, 12, 16)
                  for n in range(-min(5*d, 32), min(5*d, 32)+1)})
FLOAT_OFFSETS = [float(r) for r in OFFSETS]


def _cost(text):
    return len(text.replace(" ", "")) + 2 * text.count("sqrt")


def _near(a, b):
    return abs(a - b) < 2e-11 * max(1., abs(a), abs(b))


def _offset(number):
    i = bisect_left(FLOAT_OFFSETS, number)
    for j in (i, i-1):
        if 0 <= j < len(OFFSETS) and _near(number, FLOAT_OFFSETS[j]):
            return OFFSETS[j]
    return None


@dataclass
class Named:
    name: str
    value: object
    number: float
    degree: int

    @property
    def symbol(self):
        return sp.Symbol(self.name, positive=True)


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
        approximate = numbers[target]*multiplier + linear(other, numbers, 0.)
        sign = 1 if approximate > 0 else -1
        expression = (sign*sp.sqrt(1-sum(x*x for x in transverse))
                      - linear(other, symbols, 0)) / sp.Integer(multiplier)
        text = str(expression)
        if existing is None or _cost(text) < _cost(existing):
            proposed.append((_cost(text), text, other, sides, multiplier, sign))
    for _, text, other, sides, multiplier, sign in sorted(proposed):
        key = (target, multiplier, other, sides, sign)
        if key not in verified:
            delta = values[target]*multiplier + linear(other, values, A(0))
            sides_exact = [linear(side, values, A(0)) for side in sides]
            # Compare one square with the complementary sum. Adding all three
            # first can create an unnecessarily large intermediate compositum.
            squares = sorted((x*x for x in (delta, *sides_exact)), key=lambda x: x.degree())
            verified[key] = delta.sign() == sign and squares[0]+squares[1] == 1-squares[2]
        if verified[key]:
            return text
    return existing


def _linear_relations(value, number, parent):
    """Floating arithmetic proposes short affine relations; qqbar checks equality."""
    z, t = parent.value, parent.number
    for ypower, xpower in ((1, 1), (2, 1), (2, 2), (1, 2)):
        y, x = number**ypower, t**xpower
        for slope in SLOPES:
            offset = _offset(y - float(slope)*x)
            if offset is None:
                continue
            lhs = value if ypower == 1 else value * value
            rhs = z if xpower == 1 else z * z
            if lhs != rhs*slope + offset:
                continue
            expr = sp.Rational(slope) * parent.symbol**xpower + sp.Rational(offset)
            if ypower == 2:
                expr = sp.sqrt(expr)
                # Named magnitudes are strictly positive. Mark the symbols as
                # positive so e.g. sqrt(a**2/4) can also render as a/2.
            yield _render(expr)


def _products(value, number, parents):
    for left, right in combinations(parents, 2):
        a, b = left.number, right.number
        if not a or not b:
            continue
        for approximate, mode in ((a*b, "multiply"), (a/b, "divide"), (b/a, "reverse")):
            if not approximate:
                continue
            ratio = _offset(number/approximate)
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
    value = parse_exact(canonical)
    backend = sys.modules[A.__module__]
    ball = backend.ball_alloc(1)
    try:
        backend.get_ball(ball, value.p, 320)
        buffer = backend.ball_str(ball, 82, 0)
        try:
            text = ctypes.string_at(buffer).decode("ascii")
        finally:
            backend.free(buffer)
    finally:
        backend.ball_clear(ball, 1)
    return re.search(r"[-+]?\d+(?:\.\d*)?(?:e[-+]?\d+)?", text).group()


@lru_cache(maxsize=1)
def _field_api():
    backend = sys.modules[A.__module__]
    ptr = backend.ptr
    return (
        backend,
        backend.bind("fmpq_poly_init", [ptr]),
        backend.bind("fmpq_poly_clear", [ptr]),
        backend.bind("fmpq_poly_get_str", [ptr], ptr),
        backend.bind("qqbar_express_in_field", [ptr, ptr, ptr, ctypes.c_long, ctypes.c_int,
                                               ctypes.c_long], ctypes.c_int),
    )


class _RationalPolynomial(ctypes.Structure):
    # Public FLINT 3.x fmpq_poly_struct from fmpq_types.h. The library
    # initializes, reads and clears the polynomial and owns its coefficients.
    _fields_ = [("coeffs", ctypes.c_void_p), ("alloc", ctypes.c_long),
                ("length", ctypes.c_long), ("den", ctypes.c_long)]


def _exact_field_polynomial(generator, target):
    """FLINT proves membership and returns f with f(generator)==target."""
    backend, init, clear, get_text, express = _field_api()
    polynomial = _RationalPolynomial()
    out = ctypes.byref(polynomial)
    init(out)
    try:
        # Working precision scales with the dimension of the integer-relation
        # lattice. A failed bounded attempt has no mathematical implication.
        if not express(out, generator.p, target.p, 40, 0, 64+32*generator.degree()):
            return None
        buffer = get_text(out)
        try:
            length, *entries = ctypes.string_at(buffer).decode("ascii").split()
        finally:
            backend.free(buffer)
    finally:
        clear(out)
    if int(length) != len(entries):
        raise ArithmeticError("Invalid FLINT field polynomial")
    return tuple(map(Fraction, entries))


@lru_cache(maxsize=512)
def _field_coefficients(generator_text, target_text):
    """Seek one short polynomial over Q in a generator, then prove the equality."""
    generator, target = parse_exact(generator_text), parse_exact(target_text)
    degree = generator.degree()
    if not 3 <= degree <= 32 or degree % target.degree():
        return None
    if degree > 6:
        return _exact_field_polynomial(generator, target)
    ctx = mpmath.mp.clone()
    ctx.dps = 78
    q, x = ctx.mpf(_decimal(generator_text)), ctx.mpf(_decimal(target_text))
    relation = ctx.pslq([q**k for k in range(degree)] + [x],
                        tol=ctx.mpf("1e-61"), maxcoeff=128, maxsteps=128)
    if not relation or not relation[-1]:
        return None
    coeffs = tuple(Fraction(-c, relation[-1]) for c in relation[:-1])
    evaluated = A(0)
    for c in reversed(coeffs):
        evaluated = evaluated*generator + c
    return coeffs if evaluated == target else None


@lru_cache(maxsize=512)
def _rational_function(generator_text, target_text):
    """Propose a small rational function in a high-degree generator."""
    generator, target = parse_exact(generator_text), parse_exact(target_text)
    if generator.degree() % target.degree():
        return None
    ctx = mpmath.mp.clone()
    ctx.dps = 78
    q, x = ctx.mpf(_decimal(generator_text)), ctx.mpf(_decimal(target_text))
    for order in (1, 2, 3):
        if order >= generator.degree():
            break
        powers = [q**k for k in range(order+1)]
        relation = ctx.pslq(powers + [x*u for u in powers], tol=ctx.mpf("1e-60"),
                            maxcoeff=128, maxsteps=175)
        if not relation:
            continue
        numerator = tuple(-int(c) for c in relation[:order+1])
        denominator = tuple(int(c) for c in relation[order+1:])
        if not any(denominator):
            continue
        def evaluate(coeffs):
            result = A(0)
            for c in reversed(coeffs):
                result = result*generator + c
            return result
        d = evaluate(denominator)
        if d and d*target == evaluate(numerator):
            return numerator, denominator
    return None


@lru_cache(maxsize=512)
def _short_quotients(generator_text, coefficients):
    """Rational reconstruction in Q[t]/(m), using exact Euclidean remainders."""
    m, _ = _root_data(generator_text)
    p, r = fmpq_poly(list(m)), fmpq_poly([fmpq(c.numerator, c.denominator) for c in coefficients])
    a, b = fmpq_poly(), fmpq_poly([1])
    choices = []
    while r:
        # The invariant r == b*f mod m gives a valid representation r(q)/b(q)
        # because deg(b)<deg(m) and m is the minimal polynomial of q.
        n, d = r.coeffs(), b.coeffs()
        common = math.lcm(*(int(c.q) for c in n+d))
        integers = [int(c.p)*(common//int(c.q)) for c in n+d]
        factor = math.gcd(*integers) * (1 if d[-1] > 0 else -1)
        integers = [c//factor for c in integers]
        weight = sum(3+len(str(c)) for c in integers if c)
        choices.append((weight, tuple(integers[:len(n)]), tuple(integers[len(n):])))
        quotient, rem = divmod(p, r)
        p, r = r, rem
        a, b = b, a-quotient*b
    return [pair[1:] for pair in sorted(choices)[:2]]


def _best(value, number, description, parents, *, field_search, extended=False):
    options = []
    if description["kind"] != "algebraic_root":
        options.append(description["expression"])
    for parent in parents:
        options.extend(_linear_relations(value, number, parent))
    options.extend(_products(value, number, parents))
    if not options and field_search:
        search_parents = list(parents[:4])
        if extended:
            # Include later field generators with new extension degrees, even
            # if the first four names all live in the same quadratic field.
            for parent in parents:
                if parent.degree not in {p.degree for p in search_parents}:
                    search_parents.append(parent)
        for parent in search_parents:
            if not 3 <= parent.degree <= (32 if extended else 6):
                continue
            for square in (False, True):
                target = value*value if square else value
                if extended and parent.degree > 6:
                    relation = _rational_function(parent.value.text(), target.text())
                    if relation:
                        n, d = (sum(c*parent.symbol**i for i, c in enumerate(part))
                                for part in relation)
                        term = n/d
                        options.append(_render(sp.sqrt(term) if square else term))
                        continue
                coeffs = _field_coefficients(parent.value.text(), target.text())
                if coeffs:
                    choices = (_short_quotients(parent.value.text(), coeffs) if parent.degree > 6
                               else [(coeffs, (1,))])
                    for numerator, denominator in choices:
                        n, d = (sum(sp.Rational(c)*parent.symbol**i for i, c in enumerate(part))
                                for part in (numerator, denominator))
                        term = n/d
                        expression = _render(sp.sqrt(term) if square else term)
                        # A new isolated root can read more easily than a
                        # power-basis representation with enormous coefficients.
                        if _cost(expression) < max(100, len(str(description.get("coefficients", [])))):
                            options.append(expression)
    return min(options, key=lambda s: (_cost(s), s)) if options else None


def _root_size(description):
    coefficients = description.get("coefficients", [])
    return (len(coefficients), sum(n.bit_length() for n in coefficients))


def _symbol(index):
    # Skip q, which is reserved for a primitive algebraic quantity.
    names = "abcdefghijklmnoprstuvwxyz"
    return names[index] if index < len(names) else "a" + str(index + 1)


def present(rows, edges=()):
    """Return coordinate strings, dependency-ordered constant definitions, and a score."""
    values = {}
    normalized = []
    uses = Counter()
    for row in rows:
        line = []
        for item in row:
            value = parse_exact(item) if isinstance(item, str) else item
            if not isinstance(value, A):
                value = A(value)
            sign = value.sign()
            magnitude = -value if sign < 0 else value
            key = magnitude.text()
            values[key] = magnitude
            uses[key] += 1
            line.append((sign, key))
        normalized.append(line)
    descriptions = describe_values(values.values())
    numbers = {k: float(v) for k, v in values.items()}
    literals = {k: d["expression"] for k, d in descriptions.items() if d["kind"] == "rational"}
    edge_recipes = _edge_recipes(normalized, edges)
    known_symbols = {key: sp.Rational(text) for key, text in literals.items()}
    pending = sorted((k for k in values if k not in literals),
                     key=lambda k: (values[k].degree(), _root_size(descriptions[k]),
                                    _cost(descriptions[k]["expression"]), -uses[k], k))
    degree_limit = min((values[k].degree() for k in pending
                        if descriptions[k]["kind"] == "algebraic_root"), default=0)
    # A short primitive element can appear as a squared coordinate. Introduce
    # it when this replaces an opaque higher-degree root by a lower-degree one.
    auxiliary = []
    if degree_limit > 3:
        for key in pending:
            value = values[key]
            if descriptions[key]["kind"] == "algebraic_root" and value.degree() <= 16:
                square = value*value
                if 3 <= square.degree() < degree_limit and square.text() not in values:
                    d = describe_values([square])[square.text()]
                    if d["kind"] == "algebraic_root":
                        auxiliary.append((_root_size(d), square.text(), square, d))
        if auxiliary:
            _, key, value, description = min(auxiliary, key=lambda x: (x[0], x[1]))
            values[key], descriptions[key] = value, description
            pending.insert(0, key)

    constants, parents = [], []
    names = {}
    has_q = False
    simple_index = 0
    score = 0
    verified_edges = {}
    while pending:
        eligible = parents if len(parents) <= 12 else parents[:6] + parents[-6:]
        # For a small collection try the readily derivable quantities before
        # adding an independent root. This avoids ordering a quotient before
        # the simpler generator it needs.
        count = min(len(pending), 6) if len(pending) <= 12 and parents else 1
        alternatives = []
        for i, key in enumerate(pending[:count]):
            value, d = values[key], descriptions[key]
            number = float(value)
            expr = _best(value, number, d, eligible, field_search=False)
            expr = _edge_expression(key, edge_recipes[key], known_symbols, values, numbers, expr,
                                    verified_edges)
            alternatives.append((expr is None, _cost(expr) if expr else i, i, expr))
        _, _, idx, expr = min(alternatives)
        key = pending.pop(idx)
        value, d = values[key], descriptions[key]
        if expr is None and len(values) <= 64:
            expr = _best(value, float(value), d, eligible, field_search=True,
                         extended=len(values) <= 24)
        if expr is None and not has_q:
            name = "q"
            has_q = True
        else:
            name = _symbol(simple_index)
            simple_index += 1
        names[key] = name
        known_symbols[key] = sp.Symbol(name, positive=True)
        if expr is None:
            root = {k: d[k] for k in ("coefficients", "flint_root_index", "isolating_interval") if k in d}
            constants.append(dict(name=name, kind="root", approximate=float(value), **root))
            n, bits = _root_size(d)
            score += 22 + 4*n + bits/4
        else:
            constants.append(dict(name=name, expression=expr))
            score += 5 + _cost(expr)
        parents.append(Named(name, value, float(value), value.degree()))
    symbols = {**literals, **names}
    coordinates = [[("-" if sign < 0 else "") + symbols[key] for sign, key in row]
                   for row in normalized]
    score += sum(_cost(s) for row in coordinates for s in row)/8
    return dict(coordinates=coordinates, constants=constants, score=score)
