"""Exact real-algebraic realization of an anchored regular-face complex.

Shared affine/Groebner elimination first identifies finite complex ideals.
Finite real roots are enumerated by exact lexicographic fibre isolation with
certified algebraic coefficient embeddings. Unsupported isolation and real
finiteness questions retain the rigorous nonlinear SAT/quantifier-elimination
fallback. That fallback represents algebraic constants by rational defining
polynomials and isolating intervals; a time limit never establishes emptiness.
"""
from __future__ import annotations

from itertools import combinations
import multiprocessing as mp
import queue
import time

import sympy as S
import z3
from z3.z3util import get_vars
from .arithmetic import Undecided as AlgebraicUndecided, interval as _ball
from .algebraic import (exact_to_z3, sympy_from_z3 as algebraic_value,
                        rational_to_z3 as _rational,
                        isolated_coefficient as _isolated_coefficient)
from .polygon import chord_squared, gauge_polygon
from .finite_system import reduce_system, enumerate_finite, lex_basis
from .result_contracts import require_complete


class ExactZ3:
    """Translate polynomial constraints over rational auxiliary coefficients.

    A coefficient's minimal polynomial and certified isolating interval fix
    its real embedding exactly. Keeping these rational equations visible to
    nonlinear SAT avoids the expensive internal algebraic-numeral expansion
    seen in otherwise small existential systems. Scalar/kernel arithmetic
    continues to use the shared exact-numeral conversion separately.
    """
    def __init__(self, symbols):
        self.symbols = dict(symbols)
        self.constants = {}
        self.constraints = []
        self._occupied_variables = [v for expression in self.symbols.values() for v in get_vars(expression)]

    def __call__(self, e):
        e = S.sympify(e)
        if e in self.symbols:
            return self.symbols[e]
        if e.is_Rational:
            return _rational(e)
        if e.is_Add:
            return sum((self(a) for a in e.args), z3.RealVal(0))
        if e.is_Mul:
            result = z3.RealVal(1)
            for factor in e.args:
                result *= self(factor)
            return result
        if e.is_Pow and e.exp.is_Integer:
            return self(e.base)**int(e.exp)
        if e.free_symbols:
            raise AlgebraicUndecided(f'Non-polynomial expression {e}')
        if e not in self.constants:
            polynomial, lo, hi = _isolated_coefficient(e)
            if polynomial is None:
                self.constants[e] = _rational(lo)
            else:
                value = z3.FreshReal('exact_coefficient')
                while any(z3.eq(value, variable) for variable in self._occupied_variables):
                    value = z3.FreshReal('exact_coefficient')
                self._occupied_variables.append(value)
                relation = z3.RealVal(0)
                for coefficient in polynomial.all_coeffs():
                    relation = relation*value + _rational(coefficient)
                self.constants[e] = value
                self.constraints.extend([relation == 0,
                                         value > _rational(lo), value < _rational(hi)])
        return self.constants[e]


def _systems(faces, face_indices, fixed_points):
    ids = tuple(dict.fromkeys(face_indices))
    if not ids:
        raise ValueError('A realization fragment must contain a face')
    selected = [faces[i] for i in ids]
    labels = sorted({v for f in selected for v in f})
    fixed = gauge_polygon(selected[0]) if fixed_points is None else {
        int(v): tuple(map(S.sympify, xyz)) for v, xyz in fixed_points.items()}
    if not set(fixed) <= set(labels):
        raise ValueError('Every fixed vertex must belong to the selected fragment')
    unknown = [v for v in labels if v not in fixed]
    symbols = tuple(S.Symbol(f'v{v}_{k}', real=True) for v in unknown for k in range(3))
    points = dict(fixed)
    points.update({v: tuple(symbols[3*i:3*i+3]) for i, v in enumerate(unknown)})
    equations = set()
    for face in selected:
        n = len(face)
        for i, j in combinations(range(n), 2):
            delta = [a-b for a, b in zip(points[face[i]], points[face[j]])]
            equations.add(S.expand(sum(x*x for x in delta)-chord_squared(n, min(j-i, n-(j-i)))))
    equations.discard(S.Integer(0))
    distinct = []
    for a, b in combinations(labels, 2):
        d = S.expand(sum((x-y)**2 for x, y in zip(points[a], points[b])))
        distinct.append(d)
    return labels, points, fixed, symbols, sorted(equations, key=S.default_sort_key), distinct


def _has_quantifier(e):
    return z3.is_quantifier(e) or any(_has_quantifier(x) for x in e.children())


def _four_triangle_star_flex(faces, ids, fixed):
    """An anchored 60/60/60/60 spherical quadrilateral always flexes."""
    if len(ids) != 4 or len(fixed) != 3 or any(len(faces[i]) != 3 for i in ids):
        return False
    sets = [set(faces[i]) for i in ids]
    centre = set.intersection(*sets)
    if len(centre) != 1 or len(set.union(*sets)) != 5 or set(fixed) not in sets:
        return False
    if any(sum(len(a & b) == 2 for b in sets if b != a) != 2 for a in sets):
        return False
    if any(len(a & b) not in (1, 2) for a, b in combinations(sets, 2)):
        return False
    if not all(S.simplify(sum((a-b)**2 for a,b in zip(fixed[u],fixed[v]))-1) == 0
               for u,v in combinations(fixed,2)):
        return False
    return True


def _real_finiteness(zvars, equations, background):
    """Decide existence of a non-isolated point of this semialgebraic set."""
    if not zvars:
        return True, 'No unknown coordinates'
    y = [z3.FreshReal('neighbor') for _ in zvars]
    eps = z3.FreshReal('radius')
    substitute = list(zip(zvars, y))
    nearby_conditions = z3.substitute(equations, *substitute)
    distance2 = sum((a-b)**2 for a, b in zip(zvars, y))
    accumulation = z3.Exists(zvars, z3.And(
        equations,
        z3.ForAll([eps], z3.Implies(eps > 0,
            z3.Exists(y, z3.And(nearby_conditions, distance2 > 0, distance2 < eps*eps))))))
    goal = z3.Goal()
    goal.add(*background, accumulation)
    eliminated = z3.With(z3.Tactic('qe'), qe_nonlinear=True)(goal)
    reduced = eliminated.as_expr()
    if _has_quantifier(reduced):
        # qe2's nonlinear model-based projection can settle singular real
        # loci that the virtual-substitution tactic leaves unchanged. It can
        # also explicitly report incompleteness, which remains undecided.
        try:
            reduced = z3.Tactic('qe2')(goal).as_expr()
        except z3.Z3Exception:
            return None, 'Real isolation quantifiers remain undecided'
    if _has_quantifier(reduced):
        return None, 'Real isolation quantifiers remain undecided'
    solver = z3.SolverFor('QF_NRA')
    solver.add(reduced)
    result = solver.check()
    if result == z3.unsat:
        return True, 'Quantifier elimination proves every real solution isolated; semialgebraic discreteness implies finiteness'
    if result == z3.sat:
        return False, 'Quantifier elimination proves a non-isolated real solution'
    return None, solver.reason_unknown()


def _solve_impl(faces, face_indices, fixed_points, distinct_vertices=True):
    start = time.monotonic()
    labels, points, fixed, symbols, equations, distinct = _systems(faces, face_indices, fixed_points)
    base = dict(face_indices=list(face_indices), unknown_coordinates=len(symbols),
                equation_count=len(equations), distinct_vertices_required=distinct_vertices,
                gauge='First selected face fixed' if fixed_points is None else 'Supplied coordinates fixed exactly')
    def finish(status, reason=None, poses=None, **proof):
        return dict(status=status, poses=[] if poses is None else poses,
                    complete=status in ('finite', 'empty'),
                    proof=dict(base, **({'reason': reason} if reason else {}), **proof),
                    elapsed_seconds=time.monotonic()-start)
    if _four_triangle_star_flex(faces, face_indices, fixed):
        return finish('nonfinite', 'Four-triangle vertex star: its spherical diagonal varies in (0,120] degrees; a proper interior configuration exists at 90 degrees and the fixed triangle removes only rigid motion')
    reduction = reduce_system(equations, symbols)
    if reduction.inconsistent:
        return finish('empty', 'Exact affine/Groebner ideal is inconsistent')
    substitutions = reduction.reconstruction
    method = 'Zero-dimensional Groebner ideal over exact algebraic coefficients'
    if not reduction.finite and distinct_vertices:
        # Saturation removes only coincident-vertex components. It is shared
        # with the same elimination/enumeration backend as unsaturated ideals.
        factors = set()
        for d in distinct:
            remainder = S.expand(reduction.basis.reduce(S.expand(d.xreplace(substitutions)))[1])
            if remainder == 0:
                return finish('empty', 'An exact ideal consequence forces two target vertices to coincide')
            if remainder.free_symbols:
                factors.add(remainder)
        if factors:
            u = S.Dummy('nonzero_distances', real=True)
            saturated = reduce_system(list(reduction.equations) +
                [u*S.prod(sorted(factors, key=S.default_sort_key))-1], (u,)+reduction.variables)
            if saturated.inconsistent:
                return finish('empty', 'Exact noncoincidence-saturated ideal contains 1')
            if saturated.finite:
                substitutions = {v: S.expand(e.xreplace(saturated.reconstruction))
                                 for v, e in substitutions.items()}
                saturated.reconstruction = substitutions
                reduction = saturated
                method = 'Zero-dimensional exact ideal after saturation by every nonconstant pair-distance factor; all distinct real solutions preserved'
    isolated = enumerate_finite(reduction, positive=distinct if distinct_vertices else ())
    if isolated is not None:
        require_complete(isolated, 'Finite anchored polynomial enumeration')
        poses = [dict(id=f'A{i+1:06d}', points={v: tuple(S.sympify(e).xreplace(root)
                  for e in points[v]) for v in labels})
                 for i, root in enumerate(isolated['roots'])]
        return finish('finite' if poses else 'empty', poses=poses, finiteness=method,
                      enumeration=isolated['proof'], solution_count=len(poses))

    # Unsupported finite isolation and genuinely positive-dimensional ideals
    # retain the prior rigorous real-algebraic decision path.
    variables = reduction.variables
    solving_equations = lex_basis(reduction) if reduction.finite else list(reduction.equations)
    zvars = [z3.Real(str(x)) for x in variables]
    translator = ExactZ3(zip(variables, zvars))
    zconstraints = [translator(e) == 0 for e in solving_equations]
    if distinct_vertices:
        zconstraints.extend(translator(S.expand(d.xreplace(substitutions))) > 0 for d in distinct)
    conjunction = z3.And(*zconstraints)
    solver = z3.SolverFor('QF_NRA')
    solver.add(*translator.constraints, conjunction)
    existence = solver.check()
    if existence == z3.unsat:
        return finish('empty', 'Exact real algebraic constraints are UNSAT')
    if existence != z3.sat:
        return finish('undecided', solver.reason_unknown())
    for fi in face_indices:
        face = set(faces[fi])
        if face <= set(fixed):
            continue
        joints = set(fixed) | {v for fj in face_indices if fj != fi for v in faces[fj]}
        if len(face & joints) <= 2:
            return finish('nonfinite', 'A realized face with at most two fixed/shared joints has a continuous rigid-body motion',
                          movable_face=fi, joints=sorted(face & joints))
    finite = reduction.finite
    if not finite:
        generators = list(reduction.equations)
        regular = not generators
        if generators and len(generators) < len(variables):
            jacobian = S.Matrix(generators).jacobian(variables)
            minors = []
            for number, cols in enumerate(combinations(range(len(variables)), len(generators))):
                if number == 32:
                    break
                determinant = S.expand(jacobian[:, list(cols)].det())
                if determinant != 0:
                    minors.append(translator(determinant) != 0)
            if minors:
                rank_solver = z3.SolverFor('QF_NRA')
                rank_solver.add(*translator.constraints, conjunction, z3.Or(*minors))
                regular = rank_solver.check() == z3.sat
        if regular:
            finite, method = False, 'Exact real regular-point existence and the implicit function theorem prove a positive-dimensional family'
        else:
            finite, method = _real_finiteness(zvars, conjunction, translator.constraints)
    if finite is not True:
        return finish('nonfinite' if finite is False else 'undecided', method)
    poses = []
    while True:
        result = solver.check()
        if result == z3.unsat:
            break
        if result != z3.sat:
            return finish('undecided', solver.reason_unknown(), poses=poses, finiteness=method)
        model = solver.model()
        values = [model.eval(x, model_completion=True) for x in zvars]
        root = {x: algebraic_value(v) for x, v in zip(variables, values)}
        exact = {v: S.sympify(e).xreplace(root) for v, e in substitutions.items()}
        assignment = {v: tuple(S.sympify(x).xreplace(exact) for x in points[v]) for v in labels}
        poses.append(dict(id=f'A{len(poses)+1:06d}', points=assignment))
        solver.add(z3.Or(*[x != v for x, v in zip(zvars, values)]) if zvars else z3.BoolVal(False))
    return finish('finite', poses=poses, finiteness=method,
                  enumeration='Exact algebraic model enumeration with blocking clauses; final UNSAT',
                  solution_count=len(poses))


def _worker(output, args):
    try:
        output.put(_solve_impl(*args))
    except Exception as exc:
        output.put(dict(status='undecided', poses=[], complete=False,
                        proof=dict(reason=f'{type(exc).__name__}: {exc}')))


def solve_fragment(faces, face_indices, fixed_points=None, max_seconds=None,
                   distinct_vertices=True):
    """Enumerate a selected fragment's finite real realization set exactly.

    No external geometry is used. When ``fixed_points`` is omitted, the first
    polygon is fixed as a Euclidean gauge. A time allowance bounds the whole
    algebraic calculation in a child process; expiration returns undecided and
    never emptiness, flexibility, or a complete partial bank.
    """
    args = (faces, list(face_indices), fixed_points, distinct_vertices)
    if max_seconds is None:
        try:
            return _solve_impl(*args)
        except Exception as exc:
            return dict(status='undecided', poses=[], complete=False,
                        proof=dict(reason=f'{type(exc).__name__}: {exc}'))
    if max_seconds <= 0:
        return dict(status='undecided', poses=[], complete=False, proof=dict(reason='Time allowance exhausted'))
    context = mp.get_context('spawn')
    output = context.Queue()
    process = context.Process(target=_worker, args=(output, args))
    process.start()
    try:
        result = output.get(timeout=max_seconds)
    except queue.Empty:
        process.terminate()
        process.join()
        return dict(status='undecided', poses=[], complete=False,
                    proof=dict(reason='Time allowance expired; this fragment remains pending', max_seconds=max_seconds))
    finally:
        if process.is_alive():
            process.join(timeout=0.2)
            if process.is_alive():
                process.terminate()
                process.join()
        output.close()
    return result
