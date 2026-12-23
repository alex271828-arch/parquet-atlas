"""Shared exact elimination and complete finite real-polynomial enumeration.

Affine pivots are constants in an exact coefficient field. A zero-dimensional
ideal is enumerated through a lexicographic triangular system. Every real root
of each rational norm polynomial is isolated; certified primitive-element
recovery keeps only the requested coefficient embedding. Unsupported optimizations return no
answer, never an empty or partially complete solution bank.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import sympy as S
import z3
from sympy.polys.matrices import DomainMatrix

from .algebraic import exact_to_z3, isolate_real_roots
from .arithmetic import Undecided, interval


class UnsupportedFiniteSystem(RuntimeError):
    pass


def _report(report, stage, **values):
    if report is not None:
        report(stage, **values)


@lru_cache(maxsize=16384)
def scalar_zero(expression):
    """An exact scalar equality; no small numerical residual is accepted."""
    expression = S.sympify(expression)
    if expression.is_Rational:
        return expression == 0
    enclosure = interval(expression)
    if enclosure > 0 or enclosure < 0:
        return False
    result = z3.simplify(exact_to_z3(expression) == 0)
    if z3.is_true(result):
        return True
    if z3.is_false(result):
        return False
    raise UnsupportedFiniteSystem('Exact algebraic scalar equality unavailable')


def scalar_positive(expression):
    enclosure = interval(S.sympify(expression))
    if enclosure > 0:
        return True
    if enclosure < 0:
        return False
    result = z3.simplify(exact_to_z3(S.sympify(expression)) > 0)
    if z3.is_true(result):
        return True
    if z3.is_false(result):
        return False
    raise UnsupportedFiniteSystem('Exact algebraic scalar sign unavailable')


def exact_constant_matrix(matrix, arithmetic=None):
    """A matrix over an actual algebraic field, never formal root generators.

    SymPy's automatic ``extension=True`` can treat CRootOf constants as
    transcendental generators. Rank and polynomial reduction in that domain
    would miss their minimal-polynomial identities. Ordinary rational and
    algebraic-field matrices retain the fast automatic path. A supplied
    ExactArithmetic may already contain every coefficient in its prepared
    field; exact cached membership then avoids reconstructing that field.
    """
    matrix = S.Matrix(matrix)
    values = list(matrix)
    if any(value.free_symbols or value.has(S.Float, S.nan, S.zoo, S.oo, -S.oo)
           or value.is_algebraic is False for value in values):
        raise UnsupportedFiniteSystem('Expected fixed exact algebraic matrix coefficients')
    if arithmetic is not None and any(not value.is_Rational for value in values):
        try:
            native = [[arithmetic._field_value(value) for value in row]
                      for row in matrix.tolist()]
        except (S.polys.polyerrors.CoercionFailed, S.polys.polyerrors.IsomorphismFailed,
                S.polys.polyerrors.NotAlgebraic, ValueError, NotImplementedError):
            # A missing prepared-field membership is only an optimization
            # failure. Construct the ordinary exact coefficient field below.
            pass
        else:
            return DomainMatrix(native, matrix.shape, arithmetic.K)
    automatic = DomainMatrix.from_Matrix(matrix, extension=True).to_field()
    if automatic.domain.is_QQ or automatic.domain.is_AlgebraicField:
        return automatic
    extensions = list(dict.fromkeys(value for value in values if not value.is_Rational))
    try:
        field = S.QQ.algebraic_field(*extensions)
        return DomainMatrix([[field.from_sympy(value) for value in row]
                             for row in matrix.tolist()], matrix.shape, field)
    except (S.polys.polyerrors.BasePolynomialError, NotImplementedError, ValueError) as error:
        raise UnsupportedFiniteSystem('Exact algebraic coefficient field unavailable') from error


def exact_polynomials(equations, variables):
    """Normalize coefficient identities before degree, consistency, or ideals."""
    polynomials, options = S.parallel_poly_from_expr(equations, *variables, extension=True)
    domain = options.domain
    if domain.is_ZZ or domain.is_QQ or domain.is_AlgebraicField:
        return polynomials, domain.get_field()
    coefficients = [coefficient for polynomial in polynomials
                    for coefficient in polynomial.as_dict().values()]
    domain = exact_constant_matrix(S.Matrix([coefficients or [S.Integer(0)]])).domain
    return [S.Poly.from_dict(polynomial.as_dict(), variables, domain=domain)
            for polynomial in polynomials], domain


def affine_reduce(equations, variables, report=None):
    """Eliminate affine equations to a fixed point and retain reconstruction.

    Gaussian elimination takes place in QQ or an exact algebraic field, not
    the symbolic expression domain. No variable-dependent pivot is divided
    out, so singular branches cannot disappear.
    """
    variables = tuple(variables)
    replacements = {x: x for x in variables}
    equations = [S.sympify(e.as_expr() if isinstance(e, S.Poly) else e) for e in equations]
    rounds = 0
    while True:
        if not variables:
            if any(not scalar_zero(e) for e in equations):
                return None, (), replacements
            equations = []
            break
        polynomials, _domain = exact_polynomials(equations or [S.Integer(0)], variables)
        kept = [p for p in polynomials if not p.is_zero]
        if any(p.total_degree() == 0 for p in kept):
            return None, (), replacements
        equations = list(dict.fromkeys(p.as_expr() for p in kept))
        linear = [p.as_expr() for p in kept if p.total_degree() == 1]
        if not linear:
            break
        matrix, rhs = S.linear_eq_to_matrix(linear, variables)
        reduced, pivots = exact_constant_matrix(matrix.row_join(rhs)).rref()
        augmented = reduced.to_Matrix()
        if len(variables) in pivots:
            return None, (), replacements
        if not pivots:
            break
        free = [j for j in range(len(variables)) if j not in pivots]
        change = {variables[col]: S.expand(augmented[row, -1] - sum(
                    (augmented[row, j]*variables[j] for j in free), S.Integer(0)))
                  for row, col in enumerate(pivots)}
        replacements = {x: S.expand(e.xreplace(change)) for x, e in replacements.items()}
        equations = [S.expand(e.xreplace(change)) for e in equations]
        variables = tuple(variables[j] for j in free)
        rounds += 1
    _report(report, 'affine_reduction', variables=len(variables), equations=len(equations), rounds=rounds)
    return equations, variables, replacements


def row_reduce_polynomials(polynomials, symbols):
    """A basis for the exact constant-coefficient span of defining equations."""
    if not polynomials:
        return [], False
    monomials = sorted({mon for p in polynomials for mon, coefficient in p.terms()}, reverse=True)
    matrix = S.Matrix([[p.coeff_monomial(mon) for mon in monomials] for p in polynomials])
    reduced, pivots = exact_constant_matrix(matrix).rref()
    rows = reduced.to_Matrix()
    result = [S.Poly.from_dict({mon: rows[i,j] for j,mon in enumerate(monomials)
                               if rows[i,j] != 0}, symbols, domain=reduced.domain)
              for i in range(len(pivots))]
    return result, any(p.total_degree() == 0 and not p.is_zero for p in result)


@dataclass
class Reduction:
    equations: tuple
    variables: tuple
    reconstruction: dict
    basis: object = None
    finite: bool = False
    inconsistent: bool = False
    limited: bool = False
    groebner_rounds: int = 0


def reduce_system(equations, variables, *, max_variables=None, report=None):
    """Share affine/Gröbner reduction, including newly exposed affine rows."""
    variables = tuple(variables)
    reconstruction = {v: v for v in variables}
    rounds = 0
    while True:
        equations, free, change = affine_reduce(equations, variables, report)
        reconstruction = {v: S.expand(e.xreplace(change)) for v, e in reconstruction.items()}
        variables = free
        if equations is None:
            return Reduction((), (), reconstruction, inconsistent=True, groebner_rounds=rounds)
        if not variables:
            return Reduction((), (), reconstruction, finite=True, groebner_rounds=rounds)
        if max_variables is not None and len(variables) > max_variables:
            return Reduction(tuple(equations), variables, reconstruction, limited=True,
                             groebner_rounds=rounds)
        _report(report, 'small_polynomial_reduction', variables=len(variables), equations=len(equations))
        polynomials, domain = exact_polynomials(equations or [S.Integer(0)], variables)
        basis = S.groebner([p.as_expr() for p in polynomials], *variables,
                           domain=domain, order='grevlex')
        rounds += 1
        if list(basis) == [S.Integer(1)]:
            return Reduction((), (), reconstruction, basis=basis, inconsistent=True,
                             groebner_rounds=rounds)
        # A Gröbner calculation may expose new linear consequences (six of
        # them in C19). Repeat constant-pivot elimination before root solving.
        if any(p.total_degree() == 1 for p in basis.polys):
            equations = list(basis)
            continue
        return Reduction(tuple(basis), variables, reconstruction, basis=basis,
                         finite=bool(basis.is_zero_dimensional), groebner_rounds=rounds)


def real_roots(polynomial, *, maximum_norm_degree=128, proof=None):
    """All distinct real roots in the supplied algebraic coefficient embedding.

    Taking a field norm adds conjugate embeddings. Exact subresultant identities
    recover their field generator; certified intervals select its embedding. Repeated
    roots are kept once, including tangencies and other singular solutions.
    """
    p = polynomial if isinstance(polynomial, S.Poly) else S.Poly(polynomial, extension=True)
    if len(p.gens) != 1:
        raise UnsupportedFiniteSystem('Expected a univariate polynomial')
    coefficients = list(p.all_coeffs())
    while coefficients and scalar_zero(coefficients[0]):
        coefficients.pop(0)
    if not coefficients:
        raise UnsupportedFiniteSystem('The specialized polynomial vanishes identically')
    if len(coefficients) == 1:
        return []
    if len(coefficients) == 2:
        # The leading coefficient has just been proved nonzero; a zero
        # coefficient instead lowers the degree above and keeps that branch.
        return [S.cancel(-coefficients[1]/coefficients[0])]
    normalized, domain = exact_polynomials(
        [S.Poly.from_list(coefficients, p.gens[0], domain='EX').as_expr()], p.gens)
    return isolate_real_roots(normalized[0].all_coeffs(), p.gens[0],
                              coefficient_domain=domain,
                              maximum_norm_degree=maximum_norm_degree, proof=proof)


def lex_basis(reduction):
    """An equivalent lex basis, retaining a direct exact fallback for FGLM."""
    if reduction.basis is None:
        return list(reduction.equations)
    try:
        return list(reduction.basis.fglm('lex'))
    except (S.polys.polyerrors.NotInvertible, S.polys.polyerrors.CoercionFailed,
            NotImplementedError):
        # Some exact algebraic coefficient fields trigger a SymPy FGLM
        # pivot failure. Recomputing the same ideal in lex order is exact.
        return list(S.groebner(reduction.equations, *reduction.variables,
                               domain=reduction.basis.domain, order='lex'))


def enumerate_finite(reduction, *, positive=(), maximum_norm_degree=128):
    """Return a complete bank, or None so the caller retains its exact fallback.

    All equations are specialized on every branch. We never select one generic
    rational formula and discard its vanishing-leading-coefficient branches.
    """
    if reduction.inconsistent:
        return dict(status='empty', complete=True, poses=[], roots=[],
                    proof=dict(method='Exact inconsistent ideal', solution_count=0))
    if not reduction.finite or reduction.limited:
        return None
    isolations = []
    try:
        lex = lex_basis(reduction)
        roots = []

        def visit(variables, equations, assignment):
            active = []
            for e in equations:
                e = S.sympify(e).xreplace(assignment)
                if not e.free_symbols:
                    if not scalar_zero(e):
                        return
                else:
                    active.append(e)
            if not variables:
                recovered = {v: S.sympify(e).xreplace(assignment)
                             for v, e in reduction.reconstruction.items()}
                if all(scalar_positive(S.sympify(e).xreplace(recovered)) for e in positive):
                    roots.append(recovered)
                return
            variable = variables[-1]
            choices = []
            for e in active:
                if e.free_symbols <= {variable}:
                    # EX permits exact zero leading coefficients after a
                    # specialization to be recognized before forming a field.
                    p = S.Poly(e, variable, domain='EX')
                    coefficients = p.all_coeffs()
                    while coefficients and scalar_zero(coefficients[0]):
                        coefficients.pop(0)
                    if len(coefficients) > 1:
                        choices.append((len(coefficients), p, e))
            if not choices:
                # Degenerate specialization may require further ideal
                # consequences. Recompute from ALL remaining equations.
                branch = reduce_system(active, variables)
                answer = enumerate_finite(branch, maximum_norm_degree=maximum_norm_degree)
                if answer is None:
                    raise UnsupportedFiniteSystem('Specialized finite fibre remains unresolved')
                for child in answer['roots']:
                    visit((), active, assignment | child)
                isolations.extend(answer['proof'].get('isolations', []))
                return
            _degree, polynomial, selected = min(choices, key=lambda pair: pair[0])
            remaining = [e for e in active if e != selected]
            for root in real_roots(polynomial, maximum_norm_degree=maximum_norm_degree, proof=isolations):
                # The isolated roots satisfy the selected polynomial by
                # construction; retaining its expanded zero would force a
                # needless algebraic compositum during the next substitution.
                visit(variables[:-1], remaining, {**assignment, variable: root})

        visit(reduction.variables, lex, {})
        return dict(status='finite' if roots else 'empty', complete=True, poses=roots, roots=roots, proof=dict(
            method='Exact lexicographic fibre enumeration with real root isolation and coefficient-embedding checks',
            solution_count=len(roots), isolations=isolations,
            completeness='Every real root of each squarefree rational norm was isolated; coefficient recovery, all specialized equations and strict inequalities checked exactly'))
    except (UnsupportedFiniteSystem, Undecided, S.polys.polyerrors.BasePolynomialError,
            NotImplementedError, ValueError, TypeError, z3.Z3Exception):
        return None
