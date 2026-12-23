"""Complete real-root isolation directly in an ordered algebraic field.

Sturm's theorem applies to the specified real embedding of the coefficient
field. It needs neither a rational norm nor roots in other embeddings. Each
nonzero endpoint value is reduced exactly in that field before a certified
interval determines its sign. Refinement has no precision or iteration cap.
"""
import time

import sympy as S
from flint import arb, ctx

from .algebraic import isolated_coefficient
from .arithmetic import Undecided, interval
from .finite_system import exact_polynomials


def _rational(value):
    value = S.sympify(value)
    if not value.is_Rational:
        raise ValueError('An isolating interval requires exact rational endpoints')
    return value


def _variations(signs):
    nonzero = [sign for sign in signs if sign]
    return sum(a != b for a, b in zip(nonzero, nonzero[1:]))


class OrderedRootIsolator:
    """One exact squarefree polynomial, with reusable Sturm and sign caches.

    ``isolate()`` returns a complete bank of all distinct real roots. Each
    root is described by rational ``lower`` and ``upper`` bounds. An exact
    rational root has equal bounds and ``exact=True``. Otherwise both bounds
    are nonroots and the open interval contains exactly one root.

    ``refine(root, steps=n)`` first verifies that contract using Sturm counts,
    then performs at most n bisections; finding an exact rational root ends
    refinement early. This is precision control, not an incomplete search.
    Neither this class nor its result claims a constructed coordinate or a
    solution of any other equation imposed on the isolated parameter.
    """

    def __init__(self, polynomial, report=None):
        self.started = time.monotonic()
        if not isinstance(polynomial, S.Poly) or len(polynomial.gens) != 1:
            raise ValueError('Expected one univariate exact polynomial')
        if any(c.is_real is False for c in polynomial.all_coeffs()):
            raise ValueError('Ordered root isolation requires real coefficients')
        polynomials, self.field = exact_polynomials([polynomial.as_expr()], polynomial.gens)
        self.original_polynomial = polynomials[0].set_domain(self.field)
        if self.original_polynomial.is_zero:
            raise Undecided('Zero polynomial has a continuous root set')
        self.polynomial = self.original_polynomial.sqf_part()
        self.sequence = self.polynomial.sturm()
        self.coefficients = [p.rep.to_list() for p in self.sequence]
        self._signs = {}
        self._theta_balls = {}
        self._endpoints = {}
        self.maximum_precision = 0
        self.report = report
        self._report('ordered_sturm_sequence', degree=self.polynomial.degree(),
                     length=len(self.sequence))

    def _report(self, stage, **values):
        if self.report is not None:
            self.report(stage, seconds=time.monotonic()-self.started, **values)

    def _sign(self, value):
        if value == self.field.zero:
            return 0
        if value in self._signs:
            return self._signs[value]
        if self.field.is_QQ:
            result = 1 if value > 0 else -1
            self._signs[value] = result
            return result
        precision = 128
        old = ctx.prec
        try:
            # A nonzero algebraic field element is separated from zero in
            # every embedding. Increasing precision therefore terminates.
            while True:
                ctx.prec = precision
                self.maximum_precision = max(self.maximum_precision, precision)
                if precision not in self._theta_balls:
                    self._theta_balls[precision] = interval(self.field.ext.as_expr(), precision)
                theta = self._theta_balls[precision]
                value_ball = arb(0)
                for coefficient in value.to_list():
                    value_ball = (value_ball*theta +
                                  arb(int(coefficient.numerator))/int(coefficient.denominator))
                if value_ball > 0 or value_ball < 0:
                    result = 1 if value_ball > 0 else -1
                    self._signs[value] = result
                    return result
                precision *= 2
        finally:
            ctx.prec = old

    def _endpoint(self, endpoint):
        if endpoint not in self._endpoints:
            exact_endpoint = self.field.convert(endpoint)
            signs = []
            for row in self.coefficients:
                value = self.field.zero
                for coefficient in row:
                    value = value*exact_endpoint+coefficient
                signs.append(self._sign(value))
            self._endpoints[endpoint] = (_variations(signs), signs[0] == 0)
        return self._endpoints[endpoint]

    @staticmethod
    def _root(lower, upper):
        return dict(lower=lower, upper=upper, exact=lower == upper)

    def verify_interval(self, lower, upper):
        """Whether these bounds represent exactly one root of this polynomial."""
        lower, upper = _rational(lower), _rational(upper)
        if lower > upper:
            return False
        left, left_root = self._endpoint(lower)
        if lower == upper:
            return left_root
        right, right_root = self._endpoint(upper)
        return not left_root and not right_root and left-right == 1

    def refine(self, root, *, steps=1):
        """Return a narrower certified root interval without constructing roots."""
        if not isinstance(steps, int) or steps < 0:
            raise ValueError('Refinement steps must be a nonnegative integer')
        lower, upper = _rational(root['lower']), _rational(root['upper'])
        if not self.verify_interval(lower, upper):
            raise ValueError('Input interval does not isolate exactly one root')
        if lower == upper:
            return self._root(lower, upper)
        left, _ = self._endpoint(lower)
        for _ in range(steps):
            midpoint = (lower+upper)/2
            middle, midpoint_root = self._endpoint(midpoint)
            if midpoint_root:
                return self._root(midpoint, midpoint)
            if left-middle == 1:
                upper = midpoint
            else:
                lower, left = midpoint, middle
        return self._root(lower, upper)

    def _embedding(self):
        if self.field.is_QQ:
            return dict(domain=str(self.field), degree=1, primitive_element=None)
        primitive = self.field.ext.as_expr()
        polynomial, lower, upper = isolated_coefficient(primitive)
        if polynomial is None:
            return dict(domain=str(self.field), degree=1, primitive_element=primitive,
                        rational_value=lower)
        return dict(domain=str(self.field), degree=self.field.mod.degree(),
                    primitive_element=primitive, minimal_polynomial=polynomial.all_coeffs(),
                    isolating_interval=[lower, upper])

    def isolate(self):
        """Return every distinct real root; failures raise, never return empty."""
        minus_infinity = _variations([
            self._sign(row[0])*(-1 if polynomial.degree()%2 else 1)
            for row, polynomial in zip(self.coefficients, self.sequence)])
        plus_infinity = _variations([self._sign(row[0]) for row in self.coefficients])
        total = minus_infinity-plus_infinity
        self._report('ordered_sturm_root_count', real_roots=total)
        roots = []
        if total:
            bound = S.Integer(1)
            while True:
                left, left_root = self._endpoint(-bound)
                right, right_root = self._endpoint(bound)
                if (left == minus_infinity and right == plus_infinity
                        and not left_root and not right_root):
                    break
                bound *= 2
            pending = [(-bound, bound, left, right)]
            while pending:
                lower, upper, left, right = pending.pop()
                count = left-right
                if not count:
                    continue
                # Split at zero too, so each nonzero root has a known sign.
                if (count == 1 and not lower < 0 < upper
                        and not self._endpoint(lower)[1] and not self._endpoint(upper)[1]):
                    roots.append(self._root(lower, upper))
                    continue
                midpoint = (lower+upper)/2
                middle, midpoint_root = self._endpoint(midpoint)
                if midpoint_root:
                    roots.append(self._root(midpoint, midpoint))
                    # For a simple root, V(midpoint) is its right limit;
                    # the left limit is one larger. Count the root separately.
                    pending.append((midpoint, upper, middle, right))
                    pending.append((lower, midpoint, left, middle+1))
                else:
                    pending.append((midpoint, upper, middle, right))
                    pending.append((lower, midpoint, left, middle))
        roots.sort(key=lambda root: root['lower'])
        if len(roots) != total:
            raise ArithmeticError('Sturm isolation did not preserve the total root count')
        return dict(status='finite' if roots else 'empty', complete=True, roots=roots,
                    real_roots=total,
                    positive_roots=sum(bool(r['lower'] >= 0 and r['upper'] > 0) for r in roots),
                    original_degree=self.original_polynomial.degree(),
                    squarefree_degree=self.polynomial.degree(),
                    polynomial=self.polynomial.as_expr(), coefficient_embedding=self._embedding(),
                    proof=dict(method='Exact Sturm counts in the specified ordered coefficient field',
                               infinity_variations=[minus_infinity, plus_infinity],
                               sturm_length=len(self.sequence), endpoints_evaluated=len(self._endpoints),
                               maximum_sign_precision=self.maximum_precision),
                    seconds=time.monotonic()-self.started)


def isolate_ordered_real_roots(polynomial, report=None):
    """One-shot complete isolation; retain OrderedRootIsolator to refine roots."""
    return OrderedRootIsolator(polynomial, report=report).isolate()
