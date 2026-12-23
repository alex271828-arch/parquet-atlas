"""Shared exact algebraic coefficients and certified real embeddings.

Outward intervals select roots of exact rational polynomials. Scalar and
kernel arithmetic use exact algebraic numerals; nonlinear constraint search
uses the same root certificates as rational auxiliary equations. Finite root
isolation additionally shares primitive-element recovery and embedding checks.
No floating approximation becomes an algebraic constant or proves equality.
"""
from functools import lru_cache

import sympy as S
import z3
from z3.z3num import Numeral, isolate_roots
from flint import ctx

from .arithmetic import Undecided, interval


def rational_to_z3(value):
    value = S.Rational(value)
    return z3.RealVal(f'{int(value.p)}/{int(value.q)}')


def _numeral_ref(value):
    return (z3.RatNumRef(value.as_ast(), value.ctx) if value.is_rational()
            else z3.AlgebraicNumRef(value.as_ast(), value.ctx))


@lru_cache(maxsize=4096)
def isolated_coefficient(expression):
    """Return a rational polynomial and the interval of the specified root.

    Rational constants have the representation (None, value, None). There is
    no fixed precision cutoff: a real algebraic embedding is isolated exactly.
    """
    expression = S.sympify(expression)
    if expression.free_symbols or expression.has(S.Float) or expression.is_real is False:
        raise Undecided('Expected an exact real algebraic constant')
    if expression.is_Rational:
        return None, expression, None
    t = S.Dummy('coefficient')
    polynomial = S.Poly(S.minpoly(expression, t), t, domain=S.QQ)
    if polynomial.degree() == 1:
        return None, -polynomial.nth(0)/polynomial.nth(1), None
    intervals = polynomial.intervals(sqf=True)
    precision = max(128, ctx.prec)
    while True:
        value = interval(expression, precision)
        for lo, hi in intervals:
            lo, hi = S.Rational(lo), S.Rational(hi)
            if value > interval(lo, precision) and value < interval(hi, precision):
                return polynomial, lo, hi
        precision *= 2


@lru_cache(maxsize=4096)
def exact_to_z3(expression):
    """Convert a fixed exact scalar to an exact numeral, preserving its root."""
    expression = S.sympify(expression)
    if expression.is_Rational:
        return rational_to_z3(expression)
    if expression.is_Add:
        answer = Numeral(0)
        for term in expression.args:
            answer = answer + Numeral(exact_to_z3(term))
        return _numeral_ref(answer)
    if expression.is_Mul:
        answer = Numeral(1)
        for factor in expression.args:
            answer = answer * Numeral(exact_to_z3(factor))
        return _numeral_ref(answer)
    if expression.is_Pow and expression.exp.is_Integer:
        base, exponent = Numeral(exact_to_z3(expression.base)), int(expression.exp)
        if exponent < 0:
            if base.is_zero():
                raise Undecided('Negative integer power of exact zero')
            result = Numeral(1) / base.power(-exponent)
        else:
            result = Numeral(1) if exponent == 0 else base.power(exponent)
        return _numeral_ref(result)
    if expression.is_Pow and expression.exp == S.Rational(1, 2):
        # Preserve the selected nonnegative root compositionally. Computing
        # a minimal polynomial for the entire nested radical expands shared
        # constructions unnecessarily; native algebraic arithmetic already
        # represents its exact real value and embedding.
        base = Numeral(exact_to_z3(expression.base))
        if base.sign() < 0:
            raise Undecided('Square root of a negative real scalar')
        root = base.root(2)
        return _numeral_ref(root)
    polynomial, lo, hi = isolated_coefficient(expression)
    if polynomial is None:
        return rational_to_z3(lo)
    variable = z3.RealVar(0)
    exact_polynomial = z3.RealVal(0)
    for coefficient in polynomial.all_coeffs():
        exact_polynomial = exact_polynomial*variable + rational_to_z3(coefficient)
    # This is a univariate root-isolation problem, not a nonlinear constraint
    # search. Direct algebraic arithmetic returns every real root exactly.
    lower, upper = Numeral(rational_to_z3(lo)), Numeral(rational_to_z3(hi))
    selected = [root for root in isolate_roots(exact_polynomial)
                if lower < root < upper]
    if len(selected) != 1:
        raise Undecided('Exact algebraic interval did not select one root')
    root = selected[0]
    return (z3.RatNumRef(root.as_ast(), root.ctx) if root.is_rational()
            else z3.AlgebraicNumRef(root.as_ast(), root.ctx))


def sympy_from_z3(value):
    """Convert an exact backend rational or real-root numeral to SymPy."""
    if z3.is_rational_value(value):
        return S.Rational(value.numerator_as_long(), value.denominator_as_long())
    if z3.is_algebraic_value(value):
        x = S.Dummy('r')
        coefficients = [S.Rational(c.numerator_as_long(), c.denominator_as_long())
                        for c in value.poly()]
        polynomial = sum(c*x**i for i, c in enumerate(coefficients))
        # Both backends order real roots increasingly, with one-based Z3 and
        # zero-based SymPy indices. No approximate conjugate matching is used.
        result = S.RootOf(polynomial, value.index()-1, radicals=True)
        if result.is_real is not True:
            raise Undecided('Backend value did not identify a real root')
        return result
    raise Undecided('Expected an exact algebraic numeral, got ' + str(value))


def isolate_real_roots(coefficients, variable=None, *, maximum_norm_degree=128, proof=None,
                       coefficient_domain=None):
    """Isolate all distinct real roots over the specified real coefficient field.

    Trager's squarefree norm separates coinciding coefficient conjugates by an
    exact primitive-element shift. A linear subresultant recovers the field
    generator from each rational norm root. Polynomial remainder identities
    prove that recovery; outward intervals only select its already proved
    algebraic embedding. Failure is unsupported, never an empty solution set.
    """
    variable = S.Dummy('real_root') if variable is None else variable
    # A caller that has already constructed the exact coefficient field must
    # retain it: automatic inference can treat CRootOf as transcendental.
    p = (S.Poly.from_list(list(coefficients), variable, extension=True)
         if coefficient_domain is None else
         S.Poly.from_list(list(coefficients), variable, domain=coefficient_domain))
    if p.is_zero:
        raise NotImplementedError('Identically zero root polynomial')
    if p.degree() == 0:
        return []
    if p.degree() == 1:
        return [-p.nth(0)/p.nth(1)]
    if not (p.domain.is_QQ or p.domain.is_ZZ or p.domain.is_AlgebraicField):
        raise NotImplementedError('Unsupported exact coefficient field')
    degree_bound = p.degree() * (p.domain.mod.degree() if p.domain.is_AlgebraicField else 1)
    if degree_bound > maximum_norm_degree:
        raise NotImplementedError('Optional rational norm degree allowance exceeded')
    p = p.sqf_part()
    if not p.domain.is_AlgebraicField:
        roots = [root for root, _multiplicity in p.real_roots(multiple=False, radicals=True)]
        if proof is not None:
            proof.append(dict(variable=str(variable), degree=p.degree(),
                              rational_norm_degree=p.degree(), retained_real_roots=len(roots),
                              polynomial=S.sstr(p.as_expr())))
        return roots
    shifts, shifted, norm = p.sqf_norm()
    shift = shifts[0]
    field = p.domain
    theta = S.Dummy('coefficient_generator')
    minimal = S.Poly.from_list(field.mod.to_list(), theta, domain=S.QQ).as_expr()
    def coefficient_expression(value):
        terms = value.to_list()
        return S.Add(*(S.Rational(c)*theta**(len(terms)-1-i) for i,c in enumerate(terms)))
    lifted = S.Add(*(coefficient_expression(c)*variable**(shifted.degree()-i)
                     for i,c in enumerate(shifted.rep.to_list())))
    sequence = S.subresultants(minimal, lifted, theta)
    if len(sequence) < 2:
        raise NotImplementedError('No coefficient-field reconstruction available')
    linear = S.Poly(sequence[-2], theta)
    if linear.degree() != 1:
        raise NotImplementedError('Coefficient-field fibre is not in supported shape position')
    leading, constant = linear.all_coeffs()
    denominator = S.Poly(leading, variable, domain=S.QQ)
    if S.gcd(norm, denominator).degree() != 0:
        raise NotImplementedError('Vanishing subresultant denominator requires another exact chart')
    recovered = S.cancel(-constant/leading)
    # These checks also guard against an unsupported specialization of the
    # subresultant sequence. No division is accepted without a coprime proof.
    for equation in (minimal, lifted):
        numerator, denom = S.cancel(equation.subs(theta, recovered)).as_numer_denom()
        if (not S.Poly(numerator, variable, domain=S.QQ).rem(norm).is_zero or
                S.gcd(norm, S.Poly(denom, variable, domain=S.QQ)).degree() != 0):
            raise NotImplementedError('Coefficient recovery identity not certified')
    primitive = field.ext.as_expr()
    _polynomial, lo, hi = isolated_coefficient(primitive)
    if hi is None:
        raise NotImplementedError('Unexpected rational algebraic-field generator')
    roots = []
    candidates = norm.real_roots(multiple=False, radicals=True)
    for candidate, _multiplicity in candidates:
        embedding = recovered.subs(variable, candidate)
        precision = 128
        while True:
            value = interval(embedding, precision)
            if value > interval(lo, precision) and value < interval(hi, precision):
                roots.append(candidate-shift*primitive)
                break
            if value < interval(lo, precision) or value > interval(hi, precision):
                break
            precision *= 2
    if proof is not None:
        proof.append(dict(variable=str(variable), degree=p.degree(),
                          rational_norm_degree=norm.degree(), real_norm_roots=len(candidates),
                          retained_real_roots=len(roots), primitive_element_shift=int(shift),
                          polynomial=S.sstr(p.as_expr()), norm_polynomial=S.sstr(norm.as_expr()),
                          coefficient_recovery=S.sstr(recovered),
                          recovery='Exact subresultant identities modulo the squarefree norm; denominator coprime to norm',
                          embedding_interval=[str(lo),str(hi)]))
    return roots
