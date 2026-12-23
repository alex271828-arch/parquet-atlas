"""Bounded optional analysis of an anchored star in unit-ray coordinates.

Every fixed vertex and every repeated target label is an exact affine
constraint. A continuous family is asserted only after a verified real root
and a full-row-rank Jacobian of an equivalent reduced defining system. An
inconclusive probe is a scheduling result, never a discarded census branch.
"""
import multiprocessing as mp
import queue
import time

import sympy as S
from flint import arb

from .arithmetic import ExactArithmetic, Undecided, polygon_coefficients
from .finite_system import affine_reduce, row_reduce_polynomials


def _linear_eliminate(equations, symbols, arithmetic):
    """Use the shared exact constant-pivot elimination for affine anchors."""
    if any(S.Poly(e, *symbols).total_degree() > 1 for e in equations):
        raise ValueError('A vertex-attachment equation must be affine')
    remaining, free, mapping = affine_reduce(equations, symbols)
    return (None if remaining is None else mapping), free, len(symbols)-len(free)


def _row_reduce_polynomials(polynomials, symbols, arithmetic):
    return row_reduce_polynomials(polynomials, symbols)


def reduce_star(points,faces,ids,option,arithmetic):
    """An equivalent anchored metric system using only pivot-neighbour rays.

This routine is used inside the bounded worker. It is also exposed for focused
tests; callers should not bypass the public time allowance for arbitrary input.
    """
    a = arithmetic
    pivot = option['vertex']
    selected = sorted(set(ids)|set(option['missing_faces']))
    new_faces = list(option['missing_faces'])
    if pivot not in points or any(pivot not in faces[i] for i in new_faces):
        raise ValueError('Every added star face must contain its fixed pivot')
    origin = tuple(map(S.sympify,points[pivot]))
    neighbors = sorted({f[(f.index(pivot)+step)%len(f)]
                        for fi in new_faces for f in [list(faces[fi])] for step in (-1,1)})
    unknown = [v for v in neighbors if v not in points]
    if 3*len(unknown) > 24 or len(new_faces) > 16:
        raise Undecided('Optional ray-system size allowance exceeded')
    symbols = tuple(S.Symbol(f'r{v}_{k}',real=True) for v in unknown for k in range(3))
    rays = {v: tuple(S.sympify(points[v][k])-origin[k] for k in range(3)) for v in neighbors if v in points}
    rays.update({v: symbols[3*i:3*i+3] for i,v in enumerate(unknown)})
    # A ray label is already a global target vertex, even if another polygon
    # encounters it away from the pivot. This prevents losing identifications.
    representations = {v: tuple(origin[k]+rays[v][k] for k in range(3)) for v in neighbors}
    affine = []
    constraints = [sum(x*x for x in ray)-1 for ray in rays.values()]
    for fi in new_faces:
        face = list(faces[fi]);j=face.index(pivot);face=face[j:]+face[:j]
        pred,succ = face[-1],face[1]
        av,bv = rays[pred],rays[succ]
        constraints.append(sum(x*y for x,y in zip(av,bv))+S.cos(2*S.pi/len(face)))
        occurrence = {pivot:origin,pred:representations[pred]}
        occurrence.update({v:tuple(origin[k]+ca*av[k]+cb*bv[k] for k in range(3))
                           for v,(ca,cb) in zip(face[1:-1],polygon_coefficients(len(face)))})
        for v,xyz in occurrence.items():
            if v in points:
                affine.extend(x-S.sympify(y) for x,y in zip(xyz,points[v]))
            if v in representations:
                affine.extend(x-y for x,y in zip(xyz,representations[v]))
            else:
                representations[v] = xyz
    affine = [e for e in affine if e != 0]
    if not symbols:
        inconsistent = any(not a.equal(e,0) for e in affine+constraints)
        return dict(symbols=(),equations=(),points=dict(points),inconsistent=inconsistent,
                    proof=dict(ray_coordinates=0,affine_equations=len(affine),free_coordinates=0))
    mapping,free,rank = _linear_eliminate(affine,symbols,a)
    proof = dict(ray_coordinates=len(symbols),affine_equations=len(affine),
                 affine_rank=rank,free_coordinates=len(free),
                 fixed_vertex_labels=sorted(points),target_face_indices=selected)
    if mapping is None:
        return dict(symbols=(),equations=(),points={},inconsistent=True,proof=proof)
    reduced = []
    for e in constraints:
        e = S.expand(e.subs(mapping, simultaneous=True))
        if not free:
            if not a.equal(e,0):
                return dict(symbols=(),equations=(),points={},inconsistent=True,proof=proof)
            continue
        p = S.Poly(e,*free,domain='EX')
        terms = [(mon,a.simplify(c)) for mon,c in p.terms() if not a.equal(c,0)]
        if not terms:
            continue
        if all(not any(mon) for mon,c in terms):
            return dict(symbols=free,equations=(),points={},inconsistent=True,proof=proof)
        # Only exact zero equations and exact scalar multiples are removed.
        # A numerical rank test is never used to drop an equation.
        lead = terms[0][1]
        normalized = S.Poly.from_dict({mon:a.simplify(c/lead) for mon,c in terms},free,domain='EX')
        if normalized not in reduced:
            reduced.append(normalized)
    original_count = len(reduced)
    reduced,inconsistent = _row_reduce_polynomials(reduced,free,a) if free else ([],False)
    proof['equations_removed_by_exact_row_operations'] = original_count-len(reduced)
    proof['remaining_equations'] = len(reduced)
    return dict(symbols=free,equations=tuple(reduced),
                points={v:tuple(S.sympify(x).subs(mapping, simultaneous=True) for x in xyz)
                        for v,xyz in representations.items()},inconsistent=inconsistent,proof=proof)


def _evaluate(poly,values,arithmetic):
    answer = arb(0)
    for monomial,coefficient in poly.terms():
        term = arithmetic.ball(coefficient)
        for x,power in zip(values,monomial):
            if power:
                term *= x**power
        answer += term
    return answer


def certify_regular_family(equations,symbols,arithmetic,proposal=None):
    """Sufficient real-family certificate by a square-slice Krawczyk test.

Fix n-m free coordinates at rational values. Strict Krawczyk inclusion proves
a real zero of ALL m defining equations in the other m coordinates. A verified
contraction proves the square Jacobian minor nonsingular throughout that box.
The implicit function theorem then releases the n-m free coordinates.
    """
    import numpy as np
    from scipy.linalg import qr
    from scipy.optimize import least_squares
    a = arithmetic
    n,m = len(symbols),len(equations)
    if m >= n:
        return None
    if m == 0:
        return dict(method='No remaining metric equations after exact affine elimination',
                    family_dimension=n,metric_only=True)
    derivatives = [[p.diff(x) for x in symbols] for p in equations]
    fun = S.lambdify(symbols,[p.as_expr() for p in equations],modules='numpy',cse=True)
    jac = S.lambdify(symbols,[[p.as_expr() for p in row] for row in derivatives],modules='numpy',cse=True)
    starts = [np.asarray(proposal,dtype=float)] if proposal is not None else [
        np.random.default_rng(seed).normal(0,0.8,n) for seed in range(3)]
    for start in starts:
        candidate = least_squares(lambda x:np.asarray(fun(*x),dtype=float),start,
                  jac=lambda x:np.asarray(jac(*x),dtype=float),max_nfev=70,
                  ftol=1e-12,xtol=1e-12,gtol=1e-12)
        if not np.all(np.isfinite(candidate.x)) or np.max(np.abs(candidate.fun)) > 1e-7:
            continue
        approximate_jac = np.asarray(jac(*candidate.x),dtype=float)
        columns = list(map(int,qr(approximate_jac,pivoting=True,mode='economic')[2][:m]))
        try:
            inverse = np.linalg.inv(approximate_jac[:,columns])
        except np.linalg.LinAlgError:
            continue
        if not np.all(np.isfinite(inverse)):
            continue
        # Decimal text determines exact rationals; it is only a proposed
        # centre/preconditioner. No small floating residual proves anything.
        centre = [S.Rational(str(float(x))) for x in candidate.x]
        R = [[S.Rational(str(float(x))) for x in row] for row in inverse]
        rballs = [[a.ball(x) for x in row] for row in R]
        xballs = [a.ball(x) for x in centre]
        f0 = [_evaluate(p,xballs,a) for p in equations]
        for denominator in (10**7,10**5,10**3):
            radius = S.Rational(1,denominator)
            rb = a.ball(radius)
            delta = arb(0,rb)
            box = [x+delta if i in columns else x for i,x in enumerate(xballs)]
            J = [[_evaluate(derivatives[i][j],box,a) for j in columns] for i in range(m)]
            E = [[arb(int(i==j))-sum((rballs[i][k]*J[k][j] for k in range(m)),arb(0))
                  for j in range(m)] for i in range(m)]
            contraction = [sum((abs(x) for x in row),arb(0)) for row in E]
            if not all(q < 1 for q in contraction):
                continue
            offsets = [-sum((rballs[i][k]*f0[k] for k in range(m)),arb(0))
                       +sum((E[i][j]*delta for j in range(m)),arb(0)) for i in range(m)]
            if not all(abs(x) < rb for x in offsets):
                continue
            return dict(method='Strict interval Krawczyk inclusion and certified nonsingular Jacobian minor; implicit function theorem',
                        family_dimension=n-m,metric_only=True,dependent_coordinate_indices=columns,
                        centre_rational=list(map(str,centre)),radius_rational=str(radius),
                        preconditioner_rational=[[str(x) for x in row] for row in R],
                        contraction_row_bounds=list(map(str,contraction)),
                        krawczyk_offset_bounds=list(map(str,offsets)),
                        qualification='A metric family is not by itself a family of embedded visible fragments.')
    return None


def _analyze_impl(points,faces,ids,option,precision):
    a = ExactArithmetic(precision)
    reduced = reduce_star(points,faces,ids,option,a)
    if reduced['inconsistent']:
        return dict(status='optional_probe_undecided',reason='Exact reduced metric contradiction; defer to complete extension handling',
                    reduction=reduced['proof'])
    certificate = certify_regular_family(reduced['equations'],reduced['symbols'],a)
    if certificate is not None and certificate['family_dimension'] > 0:
        return dict(status='metric_family',proof=certificate,reduction=reduced['proof'])
    return dict(status='optional_probe_undecided',
                reason='No regular positive-dimensional metric family certified by the bounded probe',
                reduction=reduced['proof'])


def _worker(output,args):
    try:
        output.put(_analyze_impl(*args))
    except Exception as error:
        output.put(dict(status='optional_probe_undecided',reason=f'{type(error).__name__}: {error}'))


def analyze_star(points,faces,ids,option,arithmetic,max_seconds=1.0):
    """Bounded strategy probe. An incomplete probe always leaves F unchanged."""
    if max_seconds is None or max_seconds <= 0:
        return dict(status='optional_probe_undecided',reason='No optional local-analysis time allowance')
    context = mp.get_context('spawn')
    output = context.Queue()
    process = context.Process(target=_worker,args=(output,(points,faces,list(ids),option,arithmetic.precision)))
    start = time.monotonic()
    process.start()
    try:
        result = output.get(timeout=max(0.001,max_seconds-(time.monotonic()-start)))
    except queue.Empty:
        result = dict(status='optional_probe_undecided',reason='Optional anchored-star probe allowance exhausted; parent preserved')
    finally:
        if process.is_alive():
            process.terminate()
        process.join(timeout=0.2)
        output.close()
    result['elapsed_seconds'] = time.monotonic()-start
    return result
