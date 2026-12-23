"""Exact symbolic coordinates and outward interval decisions.

An interval containing zero never establishes equality. The small biquadratic
field is an optimization, not a restriction on accepted algebraic coordinates.
"""
from functools import lru_cache
import sympy as S
from sympy.polys.numberfields import primitive_element
from flint import arb, ctx
from .polygon import chord_squared, polygon_coefficients


class Undecided(RuntimeError):
    pass


def scalar_is_lazy(value):
    """A representation query only; never evaluate or compare coordinates."""
    # This bounded port accepts ordinary exact and selected implicit roots only.
    return False


def scalar_is_implicit(value):
    """Selected polynomial-root coordinates retain their own exact context."""
    return getattr(type(value), '__srp_implicit__', False) is True


def arithmetic_for(values, arithmetic=None):
    """Select the shared lazy context when present, retaining legacy callers.

    Values may be scalars, vectors, point dictionaries or nested containers.
    Different lazy contexts are imported by the selected context through its
    DAG interface; no symbolic coordinate conversion occurs here.
    """
    pending=[values]
    while pending:
        value=pending.pop()
        if scalar_is_implicit(value):
            return value.context
        if isinstance(value,dict):
            pending.extend(reversed(tuple(value.values())))
        elif isinstance(value,(list,tuple)):
            pending.extend(reversed(value))
    return arithmetic if arithmetic is not None else ExactArithmetic()


_FIELD_ERRORS = (S.polys.polyerrors.CoercionFailed,
                 S.polys.polyerrors.IsomorphismFailed,
                 S.polys.polyerrors.NotAlgebraic, ValueError, NotImplementedError)


@lru_cache(maxsize=100000)
def _radical_info(e):
    """Inspect shared expressions once, without expanding their DAG to a tree."""
    if e.is_Rational or e == S.pi:
        return False, 0
    children = [_radical_info(x) for x in e.args]
    unsupported = (not (e.is_Add or e.is_Mul or
                        (e.is_Pow and e.exp.is_Rational)) or
                   any(x[0] for x in children))
    return unsupported, min(100000, 1 + sum(x[1] for x in children))


def _integer_power_ball(value, exponent):
    """Enclose an integer power using outward rounded field operations.

    Some python-flint versions route ``arb ** int`` through a general real
    power, which is nonfinite when the base interval straddles zero, even
    for a positive integer exponent. Multiplication has no such domain
    restriction. Repeated squaring preserves every value of the input ball;
    a negative exponent retains the reciprocal's exclusion of zero.
    """
    exponent = int(exponent)
    if exponent < 0:
        value = arb(1) / value
        exponent = -exponent
    result = arb(1)
    while exponent:
        if exponent & 1:
            result = result * value
        exponent >>= 1
        if exponent:
            value = value * value
    return result


@lru_cache(maxsize=100000)
def _ball(e, precision):
    e = S.sympify(e)
    if e.is_Rational:
        return arb(int(e.p)) / int(e.q)
    if e == S.pi:
        return arb.pi()
    if e.is_Add:
        return sum((_ball(x, precision) for x in e.args), arb(0))
    if e.is_Mul:
        r = arb(1)
        for x in e.args:
            r *= _ball(x, precision)
        return r
    if e.is_Pow:
        a, b = e.args
        if b.is_Integer:
            return _integer_power_ball(_ball(a, precision), int(b))
        if b == S.Rational(1, 2):
            return _repair_zero_root(_ball(a, precision).sqrt(), a, b)
        if b.is_Rational:
            x = _ball(a, precision)
            if x < 0:
                if int(b.q) % 2 == 0:
                    raise Undecided('Even root of negative real scalar')
                return _repair_zero_root(_integer_power_ball(-((-x).root(int(b.q))), int(b.p)), a, b)
            return _repair_zero_root(_integer_power_ball(x.root(int(b.q)), int(b.p)), a, b)
    if e.func == S.cos:
        return _ball(e.args[0], precision).cos()
    if e.func == S.sin:
        return _ball(e.args[0], precision).sin()
    if isinstance(e, S.AlgebraicNumber):
        return _ball(e.as_expr(), precision)
    if isinstance(e, S.CRootOf) and e.is_real:
        interval = e._get_interval().refine_size(S.Rational(1, 2**(precision+16)))
        lo, hi = S.Rational(interval.a), S.Rational(interval.b)
        return _ball(lo, precision).union(_ball(hi, precision))
    raise Undecided('Unsupported exact scalar for interval evaluation: ' + str(e))


@lru_cache(maxsize=4096)
def _exact_zero_constant(expression):
    """Only an exact minimal-polynomial identity establishes a zero radicand."""
    expression = S.sympify(expression)
    if expression.is_Rational:
        return expression == 0
    variable = S.Dummy('zero_radicand')
    polynomial = S.Poly(S.minpoly(expression, variable), variable, domain=S.QQ)
    return polynomial.degree() == 1 and polynomial.TC() == 0


def _repair_zero_root(result, radicand, exponent):
    """Repair only a nonfinite root enclosure, using an exact zero identity.

    Dependency can make a zero radicand straddle zero at every precision.
    A tiny nonzero radicand is never rounded to zero; refinement is retained.
    """
    if result.is_finite():
        return result
    try:
        zero = _exact_zero_constant(radicand)
    except (NotImplementedError, ValueError, S.polys.polyerrors.PolynomialError):
        zero = False  # unavailable repair, never a guessed zero
    if zero:
        if exponent > 0:
            return arb(0)
        raise Undecided('A negative power of an exact-zero radicand is undefined')
    return result


def interval(expression, precision=None):
    """Evaluate an exact expression outward at an explicit cached precision.

    This entry point owns precision changes so separate consumers cannot
    populate a high-precision cache entry using a lower global precision.
    """
    if scalar_is_lazy(expression):
        return expression.context.ball(expression,precision=precision)
    old = ctx.prec
    precision = old if precision is None else int(precision)
    try:
        ctx.prec = precision
        return _ball(S.sympify(expression), precision)
    finally:
        ctx.prec = old


def nonzero_sign(expression, precision=192):
    """Refine the sign of a real algebraic scalar already proved nonzero.

    Callers must establish nonzeroness by exact arithmetic first. Separation
    of a nonzero algebraic number from zero then guarantees termination; an
    arbitrary maximum precision is not a mathematical failure condition.
    """
    expression = S.sympify(expression)
    if expression == 0:
        raise ValueError('nonzero_sign requires a proved nonzero scalar')
    precision = max(64, int(precision))
    while True:
        enclosure = interval(expression, precision)
        if enclosure > 0:
            return 1
        if enclosure < 0:
            return -1
        precision *= 2


class ExactArithmetic:
    def __init__(self, precision=192):
        self.precision = precision
        self.K = S.QQ.algebraic_field(S.sqrt(3), S.sqrt(5))
        self._field_generators = (S.sqrt(3), S.sqrt(5))
        self._field_values = {}
        self._field_failures = set()
        self._radical_aliases = {}
        self._field_degree = 4
        ctx.prec = precision

    def _field_value(self, e):
        """Evaluate exactly in the prepared number field, sharing subexpressions.

        Coercion of a complete large radical expression repeatedly constructs
        primitive elements. Only indivisible algebraic atoms need coercion;
        arithmetic on their already certified field elements is inexpensive.
        """
        e = S.sympify(e)
        if e in self._field_values:
            return self._field_values[e]
        if e in self._field_failures:
            raise S.polys.polyerrors.CoercionFailed('Scalar outside the prepared field')
        if e.is_Rational:
            value = self.K.convert(e)
        elif e.is_Add:
            value = sum((self._field_value(x) for x in e.args), self.K.zero)
        elif e.is_Mul:
            value = self.K.one
            for x in e.args:
                value *= self._field_value(x)
        elif e.is_Pow and e.exp.is_Integer:
            value = self._field_value(e.base)**int(e.exp)
        elif e.is_Pow and e.exp.is_Rational and int(e.exp.p) != 1:
            value = self._field_value(S.Pow(e.base, S.Rational(1, int(e.exp.q))))**int(e.exp.p)
        else:
            try:
                if e.is_Pow and e.exp.is_Rational:
                    # A nested radical may have a huge printed radicand but
                    # only a few coefficients in the already prepared field.
                    # Reduce that radicand before asking for any field embedding.
                    base = self._field_value(e.base)
                    canonical = S.Pow(self.K.to_sympy(base), e.exp)
                    self._radical_aliases[e] = canonical
                    if canonical in self._field_values:
                        value = self._field_values[canonical]
                    elif canonical.is_Rational:
                        value = self.K.convert(canonical)
                    elif int(e.exp.q) == 2:
                        value = self._field_sqrt(base)
                    else:
                        if _radical_info(canonical)[1] > 150:
                            raise S.polys.polyerrors.CoercionFailed('Radical embedding exceeds optional allowance')
                        value = self.K.from_sympy(canonical)
                else:
                    if isinstance(e,S.CRootOf) and self.K.mod.degree()%e.poly.degree():
                        raise S.polys.polyerrors.CoercionFailed('Root degree does not divide prepared field degree')
                    if _radical_info(e)[1] > 150:
                        raise S.polys.polyerrors.CoercionFailed('Scalar embedding exceeds optional allowance')
                    value = self.K.from_sympy(e)
            except _FIELD_ERRORS:
                self._field_failures.add(e)
                raise
        if len(self._field_values) >= 100000:
            self._field_values.clear()
        self._field_values[e] = value
        return value

    def _field_sqrt(self, value):
        """Find a square root in K exactly, then certify its positive embedding.

        Factoring x^2-value over K avoids a minimal polynomial and numerical
        conjugate matching for the original nested radical expression.
        """
        if not value:
            return self.K.zero
        x = S.Dummy('field_sqrt')
        polynomial = S.Poly.from_list([self.K.one, self.K.zero, -value], x, domain=self.K)
        for factor, _multiplicity in polynomial.factor_list()[1]:
            if factor.degree() != 1:
                continue
            coefficients = factor.rep.to_list()
            root = -coefficients[1] / coefficients[0]
            if root * root != value:
                continue
            # root^2=value!=0 is an exact nonzeroness certificate in K.
            return root if nonzero_sign(self.K.to_sympy(root), self.precision) > 0 else -root
        raise S.polys.polyerrors.CoercionFailed('Square root outside the prepared real field')

    def prepare_field(self, points, maximum_degree=64):
        """Prepare exact radical arithmetic from coordinates, including resumes.

        This is solely an identity-evaluation optimization. Unsupported or
        excessively large extensions keep the ordinary exact fallback. No
        coordinate is rounded, no root is selected numerically, and no failure
        here excludes a geometric branch. Hot growth loops supply a smaller
        degree allowance; deliberate whole-component and closed-body work can
        prepare the larger field its exact decisions actually need.
        """
        atoms, seen = [], set()
        def collect(x):
            if x in seen:
                return
            seen.add(x)
            for child in x.args:
                collect(child)
            if x.is_Pow and x.exp.is_Rational and not x.exp.is_Integer:
                # Preserve the radical wrapper even when SymPy can simplify
                # it to an Add (for example sqrt((1-sqrt(2))**2)).
                atom = S.Pow(x.base, S.Rational(1, int(x.exp.q)), evaluate=False)
                if atom not in atoms:
                    atoms.append(atom)
        for xyz in points.values():
            for x in xyz:
                x = S.sympify(x)
                # This optional preparation is deliberately limited to radical
                # towers. Building an unrestricted compositum can itself be
                # much more expensive than the geometry it would accelerate.
                if _radical_info(x)[0]:
                    return dict(prepared=False, extended=False,
                                reason='Nonradical coordinates use ordinary exact fallback')
                collect(x)
        extended = False
        for atom in atoms:
            if atom in self._field_values:
                continue
            # Guard before membership/coercion. This preparation is optional;
            # equality still has its ordinary exact fallback if it is skipped.
            degree_bound = self._field_degree * int(atom.exp.q)
            if degree_bound > maximum_degree:
                return dict(prepared=False, degree_upper_bound=degree_bound, extended=extended,
                            reason='Radical tower exceeds optimization degree allowance')
            try:
                self._field_value(atom)
                continue
            except _FIELD_ERRORS:
                pass
            canonical = self._radical_aliases.get(atom)
            if canonical is None or _radical_info(canonical)[1] > 150:
                return dict(prepared=False, extended=extended,
                            reason='Radical construction exceeds optional allowance')
            generators = tuple(dict.fromkeys(self._field_generators + (canonical,)))
            try:
                polynomial, coefficients, representations = primitive_element(generators, ex=True, polys=True)
                primitive = S.Add(*(c*g for c,g in zip(coefficients,generators)))
                field = S.QQ.algebraic_field((polynomial,primitive))
                degree = field.mod.degree()
                if degree > maximum_degree:
                    return dict(prepared=False, degree=degree, extended=extended,
                                reason='Exact field extension exceeds optimization degree allowance')
            except _FIELD_ERRORS:
                return dict(prepared=False, extended=extended,
                            reason='Field construction unavailable; ordinary exact fallback retained')
            self.K, self._field_generators, self._field_degree = field, generators, degree
            self._field_values.clear()
            self._field_failures.clear()
            self._field_values.update({g:field.dtype([S.QQ.convert(c) for c in rep],field.mod,S.QQ)
                                       for g,rep in zip(generators,representations)})
            self._field_values[atom] = self._field_values[canonical]
            extended = True
        return dict(prepared=True, degree=self._field_degree, extended=extended)

    def ball(self, e):
        ctx.prec = self.precision
        return interval(e, self.precision)

    def points_ball(self, points):
        return {v: [self.ball(x) for x in xyz] for v, xyz in points.items()}

    def divide(self, numerator, denominator):
        """Divide in the prepared exact field before constructing a reciprocal.

        Eager symbolic division can recursively inspect a shared radical DAG
        as an enormous expression tree, before ``simplify`` even receives it.
        Field division avoids that construction and certifies zero exactly.
        Outside the prepared field, retain an unevaluated reciprocal after an
        exact nonzero decision; this is an identity, not a numerical shortcut.
        """
        numerator, denominator = map(S.sympify, (numerator, denominator))
        try:
            divisor = self._field_value(denominator)
            if not divisor:
                raise ZeroDivisionError('Exact algebraic denominator is zero')
            value = self._field_value(numerator) / divisor
            result = self.K.to_sympy(value)
            self._field_values[result] = value
            return result
        except _FIELD_ERRORS:
            if self.equal(denominator, 0):
                raise ZeroDivisionError('Exact algebraic denominator is zero')
            return self.simplify(S.Mul(numerator,
                S.Pow(denominator, -1, evaluate=False), evaluate=False))

    def linear_combination(self, *terms):
        """Form a sum of exact products without eager symbolic assumptions.

        Each term is (coefficient, value). Evaluation belongs to the prepared
        field and interval routines, which traverse shared subexpressions once.
        Unevaluated Add/Mul preserve the same exact scalar outside that field.
        """
        products = []
        for coefficient, value in terms:
            coefficient, value = map(S.sympify, (coefficient, value))
            if coefficient == 0 or value == 0:
                continue
            products.append(value if coefficient == 1 else coefficient if value == 1
                            else S.Mul(coefficient, value, evaluate=False))
        if not products:
            return S.Integer(0)
        expression = products[0] if len(products) == 1 else S.Add(*products, evaluate=False)
        return self.simplify(expression)

    def multiply(self, *factors):
        """Multiply exact scalars with the same lazy construction policy."""
        factors = tuple(map(S.sympify,factors))
        if any(x == 0 for x in factors):
            return S.Integer(0)
        factors = tuple(x for x in factors if x != 1)
        if not factors:
            return S.Integer(1)
        return self.simplify(factors[0] if len(factors)==1 else S.Mul(*factors,evaluate=False))

    def sqrt(self, value):
        """Principal real square root through the shared arithmetic interface."""
        value=S.sympify(value)
        sign=self.sign(value)
        if sign<0:raise Undecided('Square root of a negative real scalar')
        return S.Integer(0) if sign==0 else self.simplify(S.Pow(value,S.Rational(1,2),evaluate=False))

    @lru_cache(maxsize=100000)
    def simplify(self, e):
        e = S.sympify(e)
        if e.is_Rational:
            return e
        if not _radical_info(e)[0]:
            try:
                value = self._field_value(e)
                if not value:
                    return S.Integer(0)
                # In larger fields keep the original short shared radical
                # expression; expanding a primitive-element polynomial can
                # make each coordinate much larger. Rational values stay small.
                canonical = self.K.to_sympy(value)
                if (self._field_degree <= 4 or len(value.to_list()) <= 1 or
                        _radical_info(canonical)[1] <= _radical_info(e)[1]):
                    return canonical
                return e
            except (S.polys.polyerrors.CoercionFailed, S.polys.polyerrors.IsomorphismFailed,
                    S.polys.polyerrors.NotAlgebraic, ValueError, NotImplementedError):
                pass
        # Keeping larger algebraic expressions factored prevents expression
        # expansion from becoming an accidental cost of every vector operation.
        return e

    @lru_cache(maxsize=100000)
    def equal(self, a, b=0):
        if a == b:
            return True
        d = S.Add(S.sympify(a),S.Mul(-1,S.sympify(b),evaluate=False),evaluate=False)
        if d == 0:
            return True
        value = self.ball(d)
        if value > 0 or value < 0:
            return False
        try:
            return not bool(self._field_value(d))
        except (S.polys.polyerrors.CoercionFailed, S.polys.polyerrors.IsomorphismFailed,
                S.polys.polyerrors.NotAlgebraic, ValueError, NotImplementedError):
            pass
        d = self.simplify(d)
        if d == 0:
            return True
        # Small legacy banks keep their cheap exact symbolic identities.
        # Forcing separate native algebraic resultants here can make even
        # sin(t)**2+cos(t)**2=1 expensive. Complex construction banks use the
        # shared LazyArithmetic backend instead of this representation.
        # Algebraic simplification is an identity operation; no residual test.
        d = S.cancel(d)
        if d == 0:
            return True
        if d.has(S.sin, S.cos):
            d = S.trigsimp(d)
            if d == 0:
                return True
        try:
            x = S.Dummy('x')
            polynomial = S.Poly(S.minpoly(d, x), x)
            if polynomial.degree() == 1 and polynomial.TC() == 0:
                return True
            return False
        except (NotImplementedError, ValueError, S.polys.polyerrors.PolynomialError) as error:
            raise Undecided('Exact equality unresolved: ' + str(d)) from error

    def nonzero_index(self, values):
        """Find an exact nonzero entry, inspecting all intervals first.

        This makes pivot selection independent of incidental row/column order.
        Exact zero decisions are needed only when no available entry separates
        from zero after the inexpensive enclosure refinements.
        """
        values=tuple(values)
        for precision in (self.precision,2*self.precision,4*self.precision):
            for index,value in enumerate(values):
                enclosure=interval(value,precision)
                if enclosure>0 or enclosure<0:
                    return index
        for index,value in enumerate(values):
            if not self.equal(value,0):
                return index
        return None

    def equal_vectors(self, left, right):
        """Filter every component before requesting any exact zero decision."""
        left,right=tuple(left),tuple(right)
        if len(left)!=len(right):return False
        differences=[S.Add(S.sympify(x),S.Mul(-1,S.sympify(y),evaluate=False),evaluate=False)
                     for x,y in zip(left,right)]
        for difference in differences:
            enclosure=self.ball(difference)
            if enclosure>0 or enclosure<0:return False
        return all(self.equal(x,y) for x,y in zip(left,right))

    @lru_cache(maxsize=100000)
    def sign(self, e):
        e = S.sympify(e)
        if e == 0:
            return 0
        value = self.ball(e)
        if value > 0:
            return 1
        if value < 0:
            return -1
        if self.equal(e, 0):
            return 0
        return nonzero_sign(e, 2*self.precision)

    def sub(self, a, b):
        return tuple(self.linear_combination((1,x),(-1,y)) for x, y in zip(a, b))

    def dot(self, a, b):
        return self.linear_combination(*zip(a,b))

    def cross(self, a, b):
        return tuple(self.linear_combination((a[i],b[j]),
                     (-1,self.linear_combination((a[j],b[i]))))
                     for i,j in ((1,2),(2,0),(0,1)))


def encode_points(points):
    if any(scalar_is_implicit(x) for xyz in points.values() for x in xyz):
        from srp_realizer._island_support.srp_islands.implicit import encode_points as encode_implicit_points
        return encode_implicit_points(points)
    # Preserve expression sharing and avoid SymPy's human-facing printer,
    # which can numerically sort very large algebraic coefficients.
    nodes, memo = [], {}
    def put(expr):
        expr = S.sympify(expr)
        if expr in memo:
            return memo[expr]
        if expr.is_Rational:
            node = ['Q',int(expr.p),int(expr.q)]
        elif expr == S.pi:
            node = ['pi']
        elif isinstance(expr,S.CRootOf):
            node = ['Root',[[int(q.p),int(q.q)] for q in map(S.Rational,expr.poly.all_coeffs())],expr.index]
        elif isinstance(expr,S.AlgebraicNumber):
            return put(expr.as_expr())
        elif expr.is_Add or expr.is_Mul or expr.is_Pow or expr.func in (S.cos,S.sin):
            node = [expr.func.__name__,*[put(x) for x in expr.args]]
        else:
            raise Undecided('Cannot serialize exact coordinate type '+expr.func.__name__)
        memo[expr] = len(nodes)
        nodes.append(node)
        return memo[expr]
    mapped = {str(v):[put(x) for x in xyz] for v,xyz in sorted(points.items())}
    return dict(format='exact-expression-dag-v1',nodes=nodes,points=mapped)


def decode_points(points, node_cache=None, *, lazy_algebraic_roots=False):
    """Decode exact coordinates, optionally sharing nodes across checkpoints.

    Cache keys contain scalar data and child node IDs, never symbolic
    expressions. Thus repeated DAGs are interned without recursively comparing
    their exponentially larger expanded trees. The cache is transient and may
    be discarded between complete calls without changing any coordinate.
    """
    if points.get('format') == 'certified-implicit-root-dag-v1':
        from srp_realizer._island_support.srp_islands.implicit import decode_points as decode_implicit_points
        return decode_implicit_points(points)
    if points.get('format') == 'lazy-real-dag-v1':
        raise Undecided('Standalone lazy algebraic coordinates are outside this optional port')
    if points.get('format') == 'exact-expression-dag-v1':
        values, identities = [], []
        node_cache = {} if node_cache is None else node_cache
        funcs = {'Add':S.Add,'Mul':S.Mul,'Pow':S.Pow,'cos':S.cos,'sin':S.sin}
        for node in points['nodes']:
            kind,*args = node
            if kind == 'Root':
                key = (kind,tuple(tuple(q) for q in args[0]),args[1])
            elif kind in ('Q','pi'):
                key = (kind,*args)
            else:
                key = (kind,*(identities[i] for i in args))
            cached = node_cache.get(key)
            if cached is not None:
                identity,value = cached
                identities.append(identity)
                values.append(value)
                continue
            if kind == 'Q':
                value = S.Rational(*args)
            elif kind == 'pi':
                value = S.pi
            elif kind == 'Root':
                coeffs,index = args
                t = S.Dummy('r')
                poly = S.Poly.from_list([S.Rational(*q) for q in coeffs],t)
                # Optional workers already constructed and isolated this exact
                # indexed root. Rebuilding the raw object avoids repeating a
                # factorization in the parent outside its worker allowance.
                # Subsequent arithmetic still uses the same polynomial and
                # index, with normal exact root isolation when needed.
                value = S.CRootOf._new(poly,index) if lazy_algebraic_roots else S.CRootOf(poly,index)
            else:
                value = funcs[kind](*[values[i] for i in args],evaluate=False)
            identity = len(node_cache)
            node_cache[key] = (identity,value)
            identities.append(identity)
            values.append(value)
        return {int(v):tuple(values[i] for i in xyz) for v,xyz in points['points'].items()}
    return {int(v): tuple(S.sympify(x) for x in xyz) for v, xyz in points.items()}


def encode_scalar(expr):
    if scalar_is_implicit(expr):
        from srp_realizer._island_support.srp_islands.implicit import scalar_description
        return scalar_description(expr)
    if scalar_is_lazy(expr):
        encoded=encode_points({0:(expr,0,0)})
        return dict(format='lazy-scalar-dag-v1',nodes=encoded['nodes'],
                    root=encoded['points']['0'][0])
    expr = S.sympify(expr)
    # This selects a display format, not a mathematical rule. Counting the
    # entire expanded expression tree can dominate a failed growth step when
    # its exact radical DAG has extensive sharing. Stop as soon as the small
    # printing allowance is used; the DAG encoder below preserves every node.
    pending, work = [expr], 0
    while pending and work < 40:
        item = pending.pop()
        if item.args:
            work += max(1, len(item.args)-1)
            if work < 40:
                pending.extend(item.args)
    if work < 40:
        return S.sstr(expr,order='none')
    encoded = encode_points({0:(expr,S.Integer(0),S.Integer(0))})
    return dict(format='exact-scalar-dag-v1',nodes=encoded['nodes'],root=encoded['points']['0'][0])


