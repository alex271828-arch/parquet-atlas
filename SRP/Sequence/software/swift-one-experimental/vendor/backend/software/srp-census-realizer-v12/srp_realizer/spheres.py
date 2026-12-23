"""Complete intersections of fixed exact spheres in three-dimensional space.

Subtracting the first sphere equation from every other one leaves a constant
coefficient affine system. Its intersection with the first sphere is empty,
a point, two points, a circle, or a sphere. No rank assumption or division by
a parameter-dependent pivot is made here: callers must supply fixed exact
real algebraic centers and squared radii, including on exceptional charts.
"""
import sympy as S

from .arithmetic import ExactArithmetic
from .finite_system import exact_constant_matrix


def _scalar(value):
    value = S.sympify(value)
    if (value.free_symbols or value.has(S.Float, S.nan, S.zoo, S.oo, -S.oo) or value.is_real is False or
            value.is_finite is False or value.is_algebraic is False):
        raise ValueError('Sphere data must be fixed exact real algebraic constants')
    return value


def _result(status, points, rank, **details):
    # The aliases contain coordinate triples, not full labelled realizations.
    # The common finite-bank gate deliberately rejects status='family'.
    return dict(status=status, complete=True, points=points, poses=points,
                affine_rank=rank, **details)


def intersect_spheres(centers, squared_radii, arithmetic=None):
    """Return the entire real intersection, using exact linear algebra.

    ``finite`` and ``empty`` results have a complete ``points`` list. A
    ``family`` result has no enumerated points; its ``family`` descriptor is
    the complete set

        center + sum(parameter[i] * directions[i]),
        sum(metric_diagonal[i] * parameter[i]**2) = squared_radius.

    The directions are independent and orthogonal. ``dimension`` is the
    dimension of this positive-dimensional set, not of its affine hull.
    With no input spheres, the family is all of R^3 and has no radial
    equation (``kind='affine'``). Families must never be consumed as finite
    solution banks or used to infer flexibility of a larger system.

    Unsupported arithmetic raises rather than manufacturing an empty bank.
    """
    centers = [tuple(_scalar(x) for x in center) for center in centers]
    squared_radii = [_scalar(r) for r in squared_radii]
    if len(centers) != len(squared_radii):
        raise ValueError('Every sphere requires exactly one squared radius')
    if any(len(center) != 3 for center in centers):
        raise ValueError('Sphere centers must have three coordinates')
    a = arithmetic if arithmetic is not None else ExactArithmetic()
    zero = S.Integer(0)
    standard = [(S.Integer(1), zero, zero),
                (zero, S.Integer(1), zero),
                (zero, zero, S.Integer(1))]
    if not centers:
        return _result('family', [], 0, family=dict(
            kind='affine', dimension=3, center=(zero, zero, zero),
            directions=standard))
    for radius in squared_radii:
        if a.sign(radius) < 0:
            return _result('empty', [], None, reason='Negative squared radius')

    origin = centers[0]
    radius = squared_radii[0]
    rows = []
    for center, other_radius in zip(centers[1:], squared_radii[1:]):
        difference = a.sub(center, origin)
        rhs = a.simplify((a.dot(difference, difference)+radius-other_radius)/2)
        rows.append([*difference, rhs])
    if rows:
        domain_matrix = exact_constant_matrix(S.Matrix(rows), arithmetic=a)
        reduced, pivots = domain_matrix.rref()
        if 3 in pivots:
            return _result('empty', [], len(pivots)-1,
                           reason='Inconsistent subtracted sphere equations')
        matrix = reduced.to_Matrix()
    else:
        pivots = ()
        matrix = S.zeros(0, 4)
    rank = len(pivots)
    free = [j for j in range(3) if j not in pivots]
    particular = [zero, zero, zero]
    for row, col in enumerate(pivots):
        particular[col] = matrix[row, 3]

    # RREF supplies an independent null basis. Exact Gram--Schmidt makes the
    # projection and the surviving sphere equation diagonal, for every rank.
    directions, weights = [], []
    for col in free:
        direction = list(standard[col])
        for row, pivot in enumerate(pivots):
            direction[pivot] = -matrix[row, col]
        for previous, weight in zip(directions, weights):
            factor = a.simplify(a.dot(direction, previous)/weight)
            direction = [a.simplify(x-factor*y) for x, y in zip(direction, previous)]
        direction = tuple(direction)
        weight = a.dot(direction, direction)
        # Independence of the RREF basis proves this weight is strictly
        # positive. This guard detects a violated arithmetic contract.
        if a.sign(weight) <= 0:
            raise ArithmeticError('Exact sphere null basis lost independence')
        directions.append(direction)
        weights.append(weight)

    closest = tuple(particular)
    for direction, weight in zip(directions, weights):
        factor = a.simplify(a.dot(closest, direction)/weight)
        closest = tuple(a.simplify(x-factor*y) for x, y in zip(closest, direction))
    residual = a.simplify(radius-a.dot(closest, closest))
    residual_sign = a.sign(residual)
    center = tuple(a.simplify(x+y) for x, y in zip(origin, closest))
    if residual_sign < 0 or (not free and residual_sign != 0):
        return _result('empty', [], rank, reason='Affine flat misses the sphere')
    if residual_sign == 0:
        return _result('finite', [center], rank)
    if len(free) == 1:
        scale = a.simplify(S.sqrt(residual/weights[0]))
        points = [tuple(a.simplify(x+sign*scale*y)
                        for x, y in zip(center, directions[0])) for sign in (-1, 1)]
        return _result('finite', points, rank)
    return _result('family', [], rank, family=dict(
        kind='sphere', dimension=len(free)-1, center=center,
        directions=directions, metric_diagonal=weights,
        squared_radius=residual))
