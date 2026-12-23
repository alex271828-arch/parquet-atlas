"""Exact selected polynomial roots with lazy, rigorously enclosed coordinates.

A scalar is an expression DAG evaluated at the unique root in a certified
rational box.  The box is an enclosure, never the value of the scalar.  New
finite constructions append arithmetic nodes; no primitive algebraic field or
expanded radical expression is required.  Undecided zero tests remain errors.
"""
from contextlib import contextmanager
from dataclasses import dataclass
from hashlib import sha256
import json
import math

import numpy as np
import sympy as S
from flint import arb, ctx

from srp_realizer._island_support.srp_exact.arithmetic import ExactArithmetic, Undecided

FORMAT = 'certified-implicit-root-dag-v1'


@contextmanager
def precision(bits):
    previous = ctx.prec
    ctx.prec = bits
    try:
        yield
    finally:
        ctx.prec = previous


def is_scalar(value):
    return isinstance(value, ImplicitScalar)


def context_for(values):
    pending = [values]
    contexts = {}
    while pending:
        value = pending.pop()
        if isinstance(value, ImplicitScalar):
            contexts[value.context.identity] = value.context
        elif isinstance(value, dict):
            pending.extend(value.values())
        elif isinstance(value, (tuple, list)):
            pending.extend(value)
    if len(contexts) > 1:
        raise Undecided('Independent implicit root frames cannot be combined without a certified joint construction')
    return next(iter(contexts.values())) if contexts else None


def _dyadic(value):
    """An exact binary rational, represented without floating conversion."""
    if not value.is_exact():
        raise ValueError('A dyadic endpoint must be exact')
    mantissa, exponent = value.man_exp()
    return [int(mantissa), int(exponent)]


def _from_dyadic(value):
    if (not isinstance(value, list) or len(value) != 2 or
            any(not isinstance(x, int) for x in value)):
        raise ValueError('Invalid dyadic endpoint')
    return arb(value[0]) * (arb(2) ** value[1])


def _box_wire(box):
    # Midpoint and radius are exact dyadic rationals; the interval is explicit.
    return [dict(midpoint=_dyadic(x.mid()), radius=_dyadic(x.rad())) for x in box]


def _box_read(box):
    answer = []
    for item in box:
        midpoint, radius = _from_dyadic(item['midpoint']), _from_dyadic(item['radius'])
        if radius < 0:
            raise ValueError('Negative isolating-box radius')
        answer.append(midpoint + arb(0, radius))
    return answer


@dataclass(frozen=True)
class ImplicitScalar:
    context: object
    node: int
    __array_priority__ = 10000
    __srp_implicit__ = True

    def __add__(self, other): return self.context.linear_combination((1, self), (1, other))
    def __radd__(self, other): return self + other
    def __sub__(self, other): return self.context.linear_combination((1, self), (-1, other))
    def __rsub__(self, other): return self.context.linear_combination((1, other), (-1, self))
    def __neg__(self): return self.context.multiply(-1, self)
    def __mul__(self, other): return self.context.multiply(self, other)
    def __rmul__(self, other): return self * other
    def __truediv__(self, other): return self.context.divide(self, other)
    def __rtruediv__(self, other): return self.context.divide(other, self)
    def __pow__(self, exponent): return self.context.power(self, exponent)
    def __float__(self):
        raise TypeError('Implicit exact values require an explicit interval approximation')
    def __repr__(self):
        return f'ImplicitScalar({self.context.identity[:12]}, node={self.node})'


class ImplicitContext:
    def __init__(self, variables, *, precision_bits=256, metadata=None):
        self.variables = tuple(variables)
        if len(set(self.variables)) != len(self.variables):
            raise ValueError('Duplicate implicit-root variables')
        self.precision = int(precision_bits)
        self.max_automatic_precision = max(4096, self.precision)
        self.exact = ExactArithmetic(precision=self.precision)
        self.metadata = dict(metadata or {})
        self.nodes, self.constants = [], []
        self._nodes, self._constants = {}, {}
        self.equations, self.jacobian = [], []
        self.box, self.initial_box = [], []
        self.initial_box_encoding = None
        self.certification = None
        self.identity = 'constructing'
        self._cache, self._constant_balls = {}, {}
        self._imports = {}
        self._zero_rows = None
        self._polynomials = {}
        self._vars = {value: i for i, value in enumerate(self.variables)}
        self.zero = self.constant(0)
        self.one = self.constant(1)

    def _node(self, kind, *args):
        key = (kind, *args)
        if key not in self._nodes:
            self._nodes[key] = len(self.nodes)
            self.nodes.append(key)
        return ImplicitScalar(self, self._nodes[key])

    def constant(self, value):
        if isinstance(value, ImplicitScalar):
            return self.import_scalar(value)
        value = S.sympify(value)
        if value.free_symbols or value.has(S.Float, S.nan, S.zoo, S.oo, -S.oo):
            raise ValueError('Implicit coefficients must be exact finite constants')
        if value not in self._constants:
            self._constants[value] = len(self.constants)
            self.constants.append(value)
        return self._node('constant', self._constants[value])

    from_exact = constant
    simplify = constant

    def import_scalar(self, value):
        if value.context is self:
            return value
        if value.context.identity != self.identity:
            raise Undecided('A joint relation is required to combine independently selected implicit roots')
        key = (id(value.context), value.node)
        if key not in self._imports:
            node = value.context.nodes[value.node]
            if node[0] == 'constant':
                result = self.constant(value.context.constants[node[1]])
            elif node[0] == 'variable':
                result = self._node(*node)
            elif node[0] == 'power':
                result = self._node('power', self.import_scalar(ImplicitScalar(value.context, node[1])).node, node[2])
            else:
                result = self._node(node[0], *(self.import_scalar(ImplicitScalar(value.context, i)).node for i in node[1:]))
            self._imports[key] = result
        return self._imports[key]

    def expression(self, expression):
        if isinstance(expression, ImplicitScalar):
            return self.import_scalar(expression)
        expression = S.sympify(expression)
        if not expression.free_symbols:
            return self.constant(expression)
        if expression in self._vars:
            return self._node('variable', self._vars[expression])
        if expression.is_Add:
            return self.linear_combination(*((1, self.expression(x)) for x in expression.args))
        if expression.is_Mul:
            return self.multiply(*(self.expression(x) for x in expression.args))
        if expression.is_Pow and expression.exp.is_Integer:
            # Compilation does not perform a root-domain sign test before its
            # root has been certified; evaluation checks any denominator.
            return self._node('power', self.expression(expression.base).node, int(expression.exp))
        if expression.is_Pow and expression.exp == S.Rational(1, 2):
            return self._node('sqrt', self.expression(expression.base).node)
        raise Undecided('Unsupported implicit coordinate expression: ' + str(expression.func))

    def _constant(self, value):
        node = self.nodes[value.node]
        return self.constants[node[1]] if node[0] == 'constant' else None

    def multiply(self, *values):
        coefficient = S.Integer(1)
        factors = []
        pending = [self.constant(x).node for x in values]
        while pending:
            index = pending.pop()
            node = self.nodes[index]
            if node[0] == 'constant':
                coefficient = self.exact.multiply(coefficient, self.constants[node[1]])
            elif node[0] == 'multiply':
                pending.extend(node[1:])
            else:
                factors.append(index)
        if coefficient == 0:
            return self.zero
        if not factors:
            return self.constant(coefficient)
        if coefficient != 1:
            factors.append(self.constant(coefficient).node)
        factors.sort()
        return ImplicitScalar(self, factors[0]) if len(factors) == 1 else self._node('multiply', *factors)

    def linear_combination(self, *terms):
        pending = [self.multiply(c, v).node for c, v in terms]
        constant = S.Integer(0)
        coefficients = {}
        while pending:
            index = pending.pop()
            node = self.nodes[index]
            if node[0] == 'add':
                pending.extend(node[1:])
                continue
            if node[0] == 'constant':
                constant = self.exact.linear_combination((1, constant), (1, self.constants[node[1]]))
                continue
            coefficient = S.Integer(1)
            if node[0] == 'multiply':
                factors = []
                for factor in node[1:]:
                    part = self.nodes[factor]
                    if part[0] == 'constant':
                        coefficient = self.exact.multiply(coefficient, self.constants[part[1]])
                    else:
                        factors.append(factor)
                index = factors[0] if len(factors) == 1 else self._node('multiply', *factors).node
            coefficients[index] = self.exact.linear_combination((1, coefficients.get(index, 0)), (1, coefficient))
        indices = [self.multiply(coefficient, ImplicitScalar(self, index)).node
                   for index, coefficient in sorted(coefficients.items()) if coefficient != 0]
        if constant != 0:
            indices.append(self.constant(constant).node)
        if not indices:
            return self.zero
        indices.sort()
        return ImplicitScalar(self, indices[0]) if len(indices) == 1 else self._node('add', *indices)

    def divide(self, numerator, denominator):
        numerator, denominator = self.constant(numerator), self.constant(denominator)
        if self.sign(denominator) == 0:
            raise ZeroDivisionError('Zero implicit denominator')
        nc, dc = self._constant(numerator), self._constant(denominator)
        if nc is not None and dc is not None:
            return self.constant(self.exact.divide(nc, dc))
        return self.multiply(numerator, self._node('power', denominator.node, -1))

    def power(self, value, exponent):
        if not isinstance(exponent, (int, S.Integer)):
            raise Undecided('Only integer implicit powers and principal square roots are supported')
        exponent = int(exponent)
        value = self.constant(value)
        if exponent == 0:
            return self.one
        if exponent == 1:
            return value
        if exponent < 0 and self.sign(value) == 0:
            raise ZeroDivisionError('Zero implicit denominator')
        exact = self._constant(value)
        if exact is not None:
            return self.constant(self.exact.simplify(exact**exponent))
        return self._node('power', value.node, exponent)

    def sqrt(self, value):
        value = self.constant(value)
        sign = self.sign(value)
        if sign < 0:
            raise Undecided('A real square-root construction has a negative radicand')
        if sign == 0:
            return self.zero
        exact = self._constant(value)
        return self.constant(self.exact.sqrt(exact)) if exact is not None else self._node('sqrt', value.node)

    def _evaluate(self, index, box, cache):
        if index in cache:
            return cache[index]
        node = self.nodes[index]
        kind = node[0]
        if kind == 'constant':
            key = (node[1], ctx.prec)
            if key not in self._constant_balls:
                self._constant_balls[key] = self.exact.ball(self.constants[node[1]])
            result = self._constant_balls[key]
        elif kind == 'variable':
            result = box[node[1]]
        elif kind == 'add':
            result = sum((self._evaluate(i, box, cache) for i in node[1:]), arb(0))
        elif kind == 'multiply':
            result = arb(1)
            for i in node[1:]:
                result *= self._evaluate(i, box, cache)
        elif kind == 'power':
            base = self._evaluate(node[1], box, cache)
            exponent = node[2]
            if exponent < 0:
                if base.contains(0):
                    raise Undecided('An implicit denominator enclosure contains zero')
                base, exponent = 1/base, -exponent
            result = arb(1)
            while exponent:
                if exponent & 1:
                    result *= base
                base *= base
                exponent //= 2
        elif kind == 'sqrt':
            base = self._evaluate(node[1], box, cache)
            if not base >= 0:
                raise Undecided('An implicit radical domain is not separated from negative values')
            result = base.sqrt()
        else:
            raise ValueError('Unknown implicit arithmetic operation')
        if not result.is_finite():
            raise Undecided('An implicit expression has no finite outward enclosure')
        cache[index] = result
        return result

    def ball(self, value, bits=None):
        value = self.constant(value)
        if bits is not None and bits > self.precision:
            self.refine(precision_bits=bits)
        with precision(self.precision):
            return self._evaluate(value.node, self.box, self._cache)

    def points_ball(self, points):
        return {v: [self.ball(x) for x in xyz] for v, xyz in points.items()}

    def _krawczyk(self, box):
        dimension = len(self.variables)
        centre = [arb(x.mid()) for x in box]
        centre_cache, full_cache = {}, {}
        values = [self._evaluate(i, centre, centre_cache) for i in self.equations]
        J0 = [[self._evaluate(i, centre, centre_cache) for i in row] for row in self.jacobian]
        J = [[self._evaluate(i, box, full_cache) for i in row] for row in self.jacobian]
        try:
            inverse = np.linalg.inv(np.array([[float(x.mid()) for x in row] for row in J0]))
        except np.linalg.LinAlgError as error:
            raise Undecided('Implicit root Jacobian has no numerical inverse proposal') from error
        if not np.isfinite(inverse).all():
            raise Undecided('Implicit root inverse proposal is nonfinite')
        # Decimal strings specify exact rational proposals; Arb rounding is
        # outward. Correctness uses strict interval inclusion, not this inverse.
        R = [[arb(str(x)) for x in row] for row in inverse]
        E = [[arb(int(i == j))-sum((R[i][k]*J[k][j] for k in range(dimension)), arb(0))
              for j in range(dimension)] for i in range(dimension)]
        result = [centre[i]-sum((R[i][k]*values[k] for k in range(dimension)), arb(0))+
                  sum((E[i][j]*(box[j]-centre[j]) for j in range(dimension)), arb(0))
                  for i in range(dimension)]
        norms = [sum((abs(x).upper() for x in row), arb(0)) for row in E]
        return result, norms

    def certify(self):
        if len(self.equations) != len(self.variables) or not self.variables:
            raise Undecided('Implicit root certification requires a nonempty square defining system')
        with precision(self.precision):
            candidate, norms = self._krawczyk(self.box)
            if not all(old.contains_interior(new) for old, new in zip(self.box, candidate)):
                raise Undecided('Implicit root Krawczyk image is not strictly inside its isolating box')
            if not all(x < 1 for x in norms):
                raise Undecided('Implicit root interval contraction has not been established')
            self.certification = dict(method='Krawczyk strict inclusion and strict interval contraction',
                                      unique_root=True, precision=self.precision,
                                      contraction_row_bounds=[x.str(40) for x in norms])
            self.box = candidate
            self._cache.clear()
        self.refine(iterations=3)

    def refine(self, iterations=1, precision_bits=None):
        if self.certification is None:
            raise Undecided('Cannot refine an uncertified selected root')
        if precision_bits is not None and precision_bits > self.precision:
            self.precision = int(precision_bits)
            self.exact = ExactArithmetic(precision=self.precision)
        with precision(self.precision):
            for _ in range(iterations):
                candidate, _ = self._krawczyk(self.box)
                # The already certified root belongs to both boxes; retaining
                # their intersection cannot discard it, even if rounding made
                # a coordinate of the Krawczyk image wider.
                self.box = [old.intersection(new) for old, new in zip(self.box, candidate)]
                if any(not value.is_finite() for value in self.box):
                    raise Undecided('Implicit root refinement failed to retain a finite enclosure')
            self._cache.clear()

    def _polynomial(self, index):
        """Exact degree<=2 coefficient map, for a cheap equation-span proof."""
        if index in self._polynomials:
            return self._polynomials[index]
        zero = (0,)*len(self.variables)
        node = self.nodes[index]
        kind = node[0]
        answer = None
        if kind == 'constant':
            answer = {zero: self.constants[node[1]]}
        elif kind == 'variable':
            monomial = list(zero); monomial[node[1]] = 1
            answer = {tuple(monomial): S.Integer(1)}
        elif kind == 'add':
            answer = {}
            for child in node[1:]:
                part = self._polynomial(child)
                if part is None:
                    answer = None; break
                for monomial, coefficient in part.items():
                    answer[monomial] = self.exact.linear_combination((1, answer.get(monomial, 0)), (1, coefficient))
        elif kind in ('multiply', 'power'):
            children = node[1:] if kind == 'multiply' else [node[1]]*node[2] if 0 <= node[2] <= 2 else None
            if children is not None:
                answer = {zero: S.Integer(1)}
                for child in children:
                    part = self._polynomial(child)
                    if part is None:
                        answer = None; break
                    product = {}
                    for left, c in answer.items():
                        for right, d in part.items():
                            monomial = tuple(x+y for x, y in zip(left, right))
                            if sum(monomial) > 2:
                                answer = None; break
                            product[monomial] = self.exact.linear_combination((1, product.get(monomial, 0)), (c, d))
                        if answer is None: break
                    if answer is None: break
                    answer = product
        if answer is not None:
            answer = {key: value for key, value in answer.items() if not self.exact.equal(value, 0)}
        self._polynomials[index] = answer
        return answer

    def _zero_by_equations(self, index):
        polynomial = self._polynomial(index)
        if polynomial is None:
            return False
        if not polynomial:
            return True
        if self._zero_rows is None:
            rows = []
            for equation in self.equations:
                row = self._polynomial(equation)
                if row is None: continue
                row = dict(row)
                for pivot, basis in rows:
                    coefficient = row.get(pivot, 0)
                    for monomial, value in basis.items():
                        row[monomial] = self.exact.linear_combination((1, row.get(monomial, 0)), (-coefficient, value))
                    row = {key: value for key, value in row.items() if not self.exact.equal(value, 0)}
                if row:
                    pivot = max(row)
                    divisor = row[pivot]
                    rows.append((pivot, {key: self.exact.divide(value, divisor) for key, value in row.items()}))
            self._zero_rows = rows
        row = dict(polynomial)
        for pivot, basis in self._zero_rows:
            coefficient = row.get(pivot, 0)
            for monomial, value in basis.items():
                row[monomial] = self.exact.linear_combination((1, row.get(monomial, 0)), (-coefficient, value))
            row = {key: value for key, value in row.items() if not self.exact.equal(value, 0)}
        return not row

    def sign(self, value):
        value = self.constant(value)
        exact = self._constant(value)
        if exact is not None:
            return self.exact.sign(exact)
        for iteration in range(3):
            enclosure = self.ball(value)
            if enclosure > 0: return 1
            if enclosure < 0: return -1
            if iteration == 0 and self._zero_by_equations(value.node): return 0
            if iteration < 2:
                if self.precision >= self.max_automatic_precision:
                    break
                self.refine(precision_bits=min(self.precision*2, self.max_automatic_precision))
        raise Undecided('An implicit-root sign remains unresolved; an interval containing zero is not an equality proof')

    def equal(self, left, right):
        return self.sign(self.linear_combination((1, left), (-1, right))) == 0

    def equal_vectors(self, left, right):
        if len(left) != len(right): return False
        differences = [self.linear_combination((1, x), (-1, y)) for x, y in zip(left, right)]
        for difference in differences:
            enclosure = self.ball(difference)
            if enclosure > 0 or enclosure < 0: return False
        return all(self.sign(difference) == 0 for difference in differences)

    def sub(self, left, right):
        return tuple(self.linear_combination((1, x), (-1, y)) for x, y in zip(left, right))

    def dot(self, left, right):
        return self.linear_combination(*zip(left, right))

    def cross(self, left, right):
        return tuple(self.linear_combination((left[i], right[j]), (-1, self.multiply(left[j], right[i])))
                     for i, j in ((1, 2), (2, 0), (0, 1)))

    def _identity_data(self):
        from srp_realizer._island_support.srp_exact.arithmetic import encode_points
        return dict(variables=[str(x) for x in self.variables],
                    nodes=self.nodes[:self.base_node_count],
                    constants=encode_points({i: (x, 0, 0) for i, x in enumerate(self.constants[:self.base_constant_count])}),
                    equations=self.equations, jacobian=self.jacobian,
                    initial_box=self.initial_box_encoding)

    def to_wire(self):
        from srp_realizer._island_support.srp_exact.arithmetic import encode_points
        return dict(identity=self.identity, variables=[str(x) for x in self.variables],
                    nodes=self.nodes, constants=encode_points({i: (x, 0, 0) for i, x in enumerate(self.constants)}),
                    equations=self.equations, jacobian=self.jacobian,
                    initial_box=self.initial_box_encoding, refined_box=_box_wire(self.box),
                    precision=self.precision, certification=self.certification,
                    base_node_count=self.base_node_count, base_constant_count=self.base_constant_count,
                    metadata=self.metadata)


def make_points(variables, equations, coordinate_expressions, root_box, *, precision=256, metadata=None):
    """Certify a selected root and return exact lazy coordinate expressions.

    ``root_box`` contains Arb enclosures, or pairs of exact rational endpoints.
    Metadata never replaces Krawczyk certification. A failed certification
    raises Undecided and cannot yield a partial accepted pose.
    """
    variables = tuple(variables)
    if any(not isinstance(x, S.Symbol) for x in variables):
        raise ValueError('Implicit variables must be SymPy symbols')
    if len(equations) != len(variables) or len(root_box) != len(variables):
        raise Undecided('Implicit defining equations, variables and box must form a square system')
    context = ImplicitContext(variables, precision_bits=precision, metadata=metadata)
    with globals()['precision'](precision):
        box = []
        for item in root_box:
            if isinstance(item, arb):
                value = item
            else:
                lo, hi = map(S.Rational, item)
                if lo >= hi:
                    raise ValueError('Isolating intervals must have positive width')
                midpoint, radius = (lo+hi)/2, (hi-lo)/2
                value = arb(int(midpoint.p))/int(midpoint.q)+arb(0, arb(int(radius.p))/int(radius.q))
            if not value.is_finite() or value.rad().is_zero():
                raise ValueError('Root-box coordinates need finite positive-width intervals')
            box.append(value)
        context.box = list(box); context.initial_box = list(box)
        context.initial_box_encoding = _box_wire(box)
        expressions = [S.sympify(x) for x in equations]
        context.equations = [context.expression(x).node for x in expressions]
        context.jacobian = [[context.expression(S.diff(e, v)).node for v in variables] for e in expressions]
        context.base_node_count = len(context.nodes)
        context.base_constant_count = len(context.constants)
        context.identity = sha256(json.dumps(context._identity_data(), sort_keys=True).encode()).hexdigest()
        context.certify()
        return {int(v): tuple(context.expression(x) for x in xyz) for v, xyz in coordinate_expressions.items()}


def encode_points(points):
    context = context_for(points)
    if context is None:
        raise ValueError('No implicit coordinates to encode')
    mapped = {str(v): [context.constant(x).node for x in xyz] for v, xyz in sorted(points.items())}
    return dict(format=FORMAT, context=context.to_wire(), points=mapped)


def decode_points(payload):
    """Restore inert arithmetic nodes and re-certify the selected root box."""
    from srp_realizer._island_support.srp_exact.arithmetic import decode_points as decode_exact
    if payload.get('format') != FORMAT:
        raise ValueError('Unsupported implicit-root transport format')
    data = payload['context']
    variables = tuple(S.Symbol(name, real=True) for name in data['variables'])
    context = ImplicitContext(variables, precision_bits=data['precision'], metadata=data.get('metadata'))
    context.constants = [value[0] for _, value in sorted(decode_exact(data['constants']).items())]
    context._constants = {value: i for i, value in enumerate(context.constants)}
    context.nodes = []
    for index, raw in enumerate(data['nodes']):
        node = tuple(raw)
        if not node: raise ValueError('Empty implicit node')
        kind = node[0]
        if kind == 'constant':
            if len(node) != 2 or not 0 <= node[1] < len(context.constants): raise ValueError('Invalid constant node')
        elif kind == 'variable':
            if len(node) != 2 or not 0 <= node[1] < len(variables): raise ValueError('Invalid variable node')
        else:
            if kind not in ('add', 'multiply', 'power', 'sqrt'): raise ValueError('Invalid implicit operation')
            children = node[1:2] if kind == 'power' else node[1:]
            if kind == 'power' and (len(node) != 3 or not isinstance(node[2], int)): raise ValueError('Invalid power node')
            if kind == 'sqrt' and len(node) != 2: raise ValueError('Invalid radical node')
            if any(not isinstance(i, int) or not 0 <= i < index for i in children): raise ValueError('Implicit DAG is not topological')
        context.nodes.append(node)
    context._nodes = {node: i for i, node in enumerate(context.nodes)}
    context.zero = context.constant(0); context.one = context.constant(1)
    context.equations = list(data['equations']); context.jacobian = data['jacobian']
    context.base_node_count = data['base_node_count']; context.base_constant_count = data['base_constant_count']
    with precision(context.precision):
        context.initial_box = _box_read(data['initial_box'])
        context.initial_box_encoding = data['initial_box']
        context.box = list(context.initial_box)
        context.identity = sha256(json.dumps(context._identity_data(), sort_keys=True).encode()).hexdigest()
        if context.identity != data['identity']:
            raise ValueError('Implicit root-definition identity mismatch')
        # Do not trust serialized success flags or a potentially narrowed box.
        context.certify()
    return {int(v): tuple(ImplicitScalar(context, i) for i in xyz) for v, xyz in payload['points'].items()}


def scalar_description(value):
    enclosure = value.context.ball(value)
    return dict(format='implicit-scalar-reference-v1', root_identity=value.context.identity,
                node=value.node, outward_enclosure=enclosure.str(50),
                meaning='Expression at the selected exact root; enclosure is not its value')


def signature(points):
    """Stable across refinement and unrelated DAG growth; no interval hashing."""
    context = context_for(points)
    if context is None:
        return None
    return (context.identity, tuple((int(v), tuple(context.constant(x).node for x in xyz))
                                    for v, xyz in sorted(points.items())))
