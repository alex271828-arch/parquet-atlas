"""Conclusive strict-kernel decisions for closed, properly embedded bodies.

For an oriented closed embedded polyhedral boundary its kernel is the
intersection of the inward face halfspaces. The caller establishes topology,
face regularity and embedding. This module decides the remaining linear
problem over the exact real algebraic coefficients. Floating LP is only an
accelerator; its status never decides existence or absence.
"""
from fractions import Fraction
import math

import numpy as np
from scipy.optimize import linprog
import sympy as S
import z3
from .arithmetic import ExactArithmetic, Undecided, nonzero_sign, encode_scalar
from .algebraic import exact_to_z3 as _z3_coefficient, sympy_from_z3 as algebraic_value
from .finite_system import exact_constant_matrix, UnsupportedFiniteSystem


def _emit(progress, event, **payload):
    if progress is not None:
        progress(event, payload)


def _strict_slacks(normals, offsets, center, arithmetic):
    """Fast rigorous primal witness: outward intervals must be strictly positive."""
    for normal, offset in zip(normals, offsets):
        value = sum((arithmetic.ball(n)*arithmetic.ball(c)
                     for n,c in zip(normal,center)), arithmetic.ball(-offset))
        if not value > 0:
            return False
    return True


def _floating_primal(normals, offsets, arithmetic):
    rows, rhs = [], []
    try:
        for normal, offset in zip(normals, offsets):
            numeric = np.array([float(arithmetic.ball(x).mid()) for x in normal])
            scale = float(np.linalg.norm(numeric))
            if not math.isfinite(scale) or scale == 0:
                return None
            rows.append(list(-numeric/scale)+[1.])
            rhs.append(-float(arithmetic.ball(offset).mid())/scale)
        proposal = linprog([0.,0.,0.,-1.], A_ub=np.asarray(rows), b_ub=np.asarray(rhs),
                           bounds=[(None,None)]*3+[(0.,1.)], method='highs')
        if not proposal.success:
            return None
        center = tuple(S.Rational(Fraction(float(x)).limit_denominator(10**9))
                       for x in proposal.x[:3])
        return center if _strict_slacks(normals,offsets,center,arithmetic) else None
    except (ValueError, OverflowError, FloatingPointError, Undecided):
        return None


def _field_sign(value, field, arithmetic):
    if not value:
        return 0
    return nonzero_sign(field.to_sympy(value), arithmetic.precision)


def _solve_unique(matrix, rhs, zero, one, is_zero):
    """Exact rectangular Gaussian solve; return only a verified unique solution."""
    rows = [list(row)+[value] for row,value in zip(matrix,rhs)]
    width = len(matrix[0])
    pivots = []
    for column in range(width):
        pivot = next((i for i in range(len(pivots),len(rows))
                      if not is_zero(rows[i][column])),None)
        if pivot is None:
            continue
        r = len(pivots)
        rows[r],rows[pivot] = rows[pivot],rows[r]
        scale = rows[r][column]
        rows[r] = [x/scale for x in rows[r]]
        for i in range(len(rows)):
            if i != r and not is_zero(rows[i][column]):
                scale = rows[i][column]
                rows[i] = [x-scale*y for x,y in zip(rows[i],rows[r])]
        pivots.append(column)
    if len(pivots) != width:
        return None
    if any(all(is_zero(x) for x in row[:-1]) and not is_zero(row[-1]) for row in rows):
        return None
    answer = [zero]*width
    for r,column in enumerate(pivots):
        answer[column] = rows[r][-1]
    return answer


def _floating_dual(normals, offsets, arithmetic):
    """Propose a small Farkas support, then establish every identity exactly.

    Nonnegative weights with sum 1, weighted normal 0 and weighted offset >=0
    rule out strict feasibility. A strictly positive offset rules out weak
    feasibility too. Failure to reconstruct a certificate invokes the complete
    backend instead; no floating status can exclude a body.
    """
    try:
        eq = np.array([[float(arithmetic.ball(n[k]).mid()) for n in normals]
                       for k in range(3)]+[[1.]*len(normals)])
        costs = -np.array([float(arithmetic.ball(b).mid()) for b in offsets])
        if not np.isfinite(eq).all() or not np.isfinite(costs).all():
            return None
        proposal = linprog(costs,A_eq=eq,b_eq=[0.,0.,0.,1.],
                           bounds=[(0.,None)]*len(normals),method='highs')
        if not proposal.success:
            return None
        support = [i for i,x in enumerate(proposal.x) if x > 1e-10]
        if not support or len(support)>4:
            return None
        # The prepared global field is only an optimization. A small valid
        # dual support may involve coefficients outside it. Reconstruct that
        # support's exact coefficient field locally, including offsets from
        # the start so every certificate operation uses one common field.
        coefficient_matrix = exact_constant_matrix(
            S.Matrix([[*normals[i],offsets[i]] for i in support]), arithmetic=arithmetic)
        field = coefficient_matrix.domain
        coefficients = coefficient_matrix.to_list()
        ns = [[row[k] for row in coefficients] for k in range(3)]
        ns.append([field.one]*len(support))
        weights = _solve_unique(ns,[field.zero]*3+[field.one],field.zero,field.one,
                                lambda value:not bool(value))
        if weights is None or any(_field_sign(w,field,arithmetic)<0 for w in weights):
            return None
        # Recheck original equations, independently of elimination operations.
        if any(sum((w*row[k] for row,w in zip(coefficients,weights)),field.zero)
               for k in range(3)) or sum(weights,field.zero) != field.one:
            return None
        gap = sum((w*row[3] for row,w in zip(coefficients,weights)),field.zero)
        sign = _field_sign(gap,field,arithmetic)
        if sign < 0:
            return None
        return dict(method='Exact nonnegative halfspace combination',
                    support=support, weights_exact=[encode_scalar(field.to_sympy(w)) for w in weights],
                    weighted_normal_exact=['0','0','0'],
                    weighted_offset_exact=encode_scalar(field.to_sympy(gap)),
                    weighted_offset_sign=sign, strict_infeasible=True,
                    weak_infeasible=sign>0)
    except (ValueError, OverflowError, FloatingPointError, Undecided, UnsupportedFiniteSystem,
            S.polys.polyerrors.CoercionFailed, S.polys.polyerrors.IsomorphismFailed,
            S.polys.polyerrors.NotAlgebraic, NotImplementedError):
        return None


def _exact_feasibility(normals, offsets, strict):
    """Complete real-algebraic decision of a linear system, without a timeout."""
    coordinates = [z3.FreshReal('kernel_center') for _ in range(3)]
    solver = z3.SolverFor('QF_NRA')
    for normal,offset in zip(normals,offsets):
        value = sum((_z3_coefficient(n)*c for n,c in zip(normal,coordinates)), z3.RealVal(0))
        bound = _z3_coefficient(offset)
        solver.add(value > bound if strict else value >= bound)
    answer = solver.check()
    if answer == z3.unsat:
        return dict(feasible=False,method='Exact algebraic linear feasibility; UNSAT',strict=strict)
    if answer != z3.sat:
        raise Undecided('Exact kernel feasibility backend did not decide: ' + solver.reason_unknown())
    model = solver.model()
    values = [model.eval(c,model_completion=True) for c in coordinates]
    # Model values are exact algebraic numerals, not floating approximations.
    center = tuple(algebraic_value(value) for value in values)
    return dict(feasible=True,center=center,
                method='Exact algebraic linear feasibility; SAT',strict=strict)


def solve_halfspaces(normals, offsets, arithmetic=None, progress=None):
    """Decide n_i . c > b_i in R^3, and distinguish weak-only from empty.

    The centre is unbounded. Numeric proposal failures always reach exact
    algebraic feasibility. No required search is stopped by a time allowance.
    """
    arithmetic = arithmetic or ExactArithmetic()
    normals = [tuple(map(S.sympify,n)) for n in normals]
    offsets = list(map(S.sympify,offsets))
    if len(normals)!=len(offsets) or any(len(n)!=3 for n in normals):
        raise ValueError('Halfspaces must have three coefficients and one offset each')
    if not normals:
        return dict(status='strict_feasible',center=(S.Integer(0),)*3,
                    method='Empty system',weak_kernel_exists=True)
    _emit(progress,'closed kernel linear search',halfspaces=len(normals))
    candidate = _floating_primal(normals,offsets,arithmetic)
    if candidate is not None:
        return dict(status='strict_feasible',center=candidate,weak_kernel_exists=True,
                    method='Rational centre with strict outward interval inequalities')
    dual = _floating_dual(normals,offsets,arithmetic)
    if dual is not None and dual['weak_infeasible']:
        return dict(status='empty',weak_kernel_exists=False,proof=dual,
                    method='Exact Farkas exclusion')
    if dual is None:
        _emit(progress,'closed kernel exact fallback',strict=True,halfspaces=len(normals))
        strict = _exact_feasibility(normals,offsets,True)
        if strict['feasible']:
            return dict(status='strict_feasible',center=strict['center'],weak_kernel_exists=True,
                        method=strict['method'])
        dual = strict
    _emit(progress,'closed kernel boundary decision',halfspaces=len(normals))
    weak = _exact_feasibility(normals,offsets,False)
    if weak['feasible']:
        return dict(status='weak_only',center=weak['center'],weak_kernel_exists=True,
                    method='Exact zero-margin kernel decision',proof=dual)
    return dict(status='empty',weak_kernel_exists=False,
                method='Exact algebraic weak-kernel infeasibility',proof=dict(strict=dual,weak=weak))


def certify_closed_kernel(points, faces, arithmetic=None, progress=None):
    """Strict star-shapedness of a closed embedded polyhedron; caller proves embedding.

    Both global orientations are considered. Boundary-only kernels are
    distinguished exactly and rejected under the existing strict convention.
    """
    arithmetic = arithmetic or ExactArithmetic()
    points = {v:tuple(map(S.sympify,p)) for v,p in points.items()}
    if hasattr(arithmetic,'prepare_field'):
        arithmetic.prepare_field(points)
    normals,offsets = [],[]
    for face in faces:
        if len(face)<3:
            raise ValueError('A polygonal face requires at least three vertices')
        n = arithmetic.cross(arithmetic.sub(points[face[1]],points[face[0]]),
                             arithmetic.sub(points[face[2]],points[face[0]]))
        if all(arithmetic.equal(x,0) for x in n):
            raise ValueError('Degenerate face in closed kernel input')
        normals.append(n)
        offsets.append(arithmetic.dot(n,points[face[0]]))
    attempts = []
    for orientation in (-1,1):
        _emit(progress,'closed kernel orientation',orientation=orientation,faces=len(faces))
        result = solve_halfspaces([tuple(orientation*x for x in n) for n in normals],
                                  [orientation*b for b in offsets],arithmetic,progress)
        if result['status']=='strict_feasible':
            center = result['center']
            certificate = dict(status='certified',all_patch_points_visible=True,
                strict_kernel=True,orientation=orientation,
                center_exact=[encode_scalar(x) for x in center],
                kernel_method=result['method'],halfspaces_checked=len(faces),
                theorem='Kernel of a closed properly embedded polyhedron is the intersection of its inward face halfspaces',
                geometry_scope='closed body; topology and embedding supplied by caller')
            if all(x.is_Rational for x in center):
                certificate['center_rational'] = [S.sstr(x,order='none') for x in center]
            return certificate
        attempt = dict(orientation=orientation,**{k:v for k,v in result.items() if k!='center'})
        if 'center' in result:
            attempt['weak_center_exact'] = [encode_scalar(x) for x in result['center']]
        attempts.append(attempt)
    weak_exists = any(attempt['weak_kernel_exists'] for attempt in attempts)
    return dict(status='excluded',reason='no strict visibility kernel in either orientation' if weak_exists else
                'no weak visibility kernel in either orientation',
                strict_kernel=False,weak_kernel_exists=weak_exists,
                kernel_method='Conclusive exact closed-body halfspace feasibility',
                orientation_decisions=attempts)
