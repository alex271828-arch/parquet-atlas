"""Decide proper embedding and a possibly flat visibility kernel at one exact pose."""
from fractions import Fraction
from functools import lru_cache
import re
import sys

import sympy as sp

from .closed_kernel import ClosedStar, OUTPUTS, z
from exact_backend import compare
from universal_exact.model import orient
sys.path.insert(0,str(OUTPUTS/'srp-realizations-v0.1'))
from algebraic import A, chord, norm, sub


@lru_cache(maxsize=256)
def _intervals(coefficients):
    poly = sp.Poly.from_list(list(reversed(coefficients)), gens=sp.Symbol('x'), domain='ZZ')
    return [(Fraction(a),Fraction(b)) for (a,b),_ in poly.intervals()]


def _numeral(a):
    # FLINT's root index need not match Z3's. Identify the root by two exact
    # comparisons with the rational ends of a real-root isolating interval.
    match = re.fullmatch(r'PolynomialRootIndexed\(List\(([-0-9, ]+)\), [0-9]+\)', a.text())
    if match is None:
        raise ValueError('Unsupported qqbar polynomial serialization')
    coeff = tuple(map(int,match[1].split(',')))
    if len(coeff)==2:
        q=Fraction(-coeff[0],coeff[1])
        if a!=q:raise ArithmeticError('Invalid rational qqbar polynomial')
        return z.RealVal(str(q))
    root=z.Real('fixed_algebraic_root')
    polynomial=z.RealVal(0)
    for c in reversed(coeff):
        polynomial=polynomial*root+c
    for lo,hi in _intervals(coeff):
        if (a-lo).sign()>0 and (a-hi).sign()<0:
            solver=z.Tactic('qfnra-nlsat').solver()
            bounds=[polynomial==0,root>z.RealVal(str(lo)),root<z.RealVal(str(hi))]
            solver.add(*bounds)
            if solver.check()!=z.sat:raise ArithmeticError('Failed to isolate a real qqbar coordinate')
            m=solver.model()
            if not all(z.is_true(z.simplify(m.eval(t))) for t in bounds):
                raise ArithmeticError('Invalid isolated-root model')
            return m.eval(root)
    raise ArithmeticError('No exact isolating interval contains this qqbar coordinate')


def classify_pose(faces, points):
    """Classify the supplied pose. An UNSAT result excludes only this fixed metric pose."""
    faces=orient(faces)
    if set(points)!={v for f in faces for v in f} or any(len(p)!=3 for p in points.values()):
        raise ValueError('Exact points do not match the face labels')
    points={v:tuple(A(x) if not isinstance(x,A) else x for x in p) for v,p in points.items()}
    for f in faces:
        for i,v in enumerate(f):
            for j,w in enumerate(f[:i]):
                if norm(sub(points[v],points[w]))!=chord(len(f),i-j):
                    return dict(status='excluded',geometry_certified=False,reason='prescribed chord mismatch',
                                face=f, vertices=[v,w])
    cache={}
    for p in points.values():
        for x in p:
            if x.text() not in cache:cache[x.text()]=_numeral(x)
    fixed={v:[cache[x.text()] for x in p] for v,p in points.items()}
    star=ClosedStar(faces,fixed)
    orientation=compare(z.simplify(star.volume6),0)
    if not orientation:
        return dict(status='excluded',geometry_certified=False,reason='zero signed volume')
    if orientation<0:
        faces=[f[::-1] for f in faces]
        star=ClosedStar(faces,fixed)
    solver=z.Tactic('qfnra-nlsat').solver()
    solver.add(*[z.simplify(t) for t in star.constraints])
    verdict=solver.check()
    result=dict(method='exact fixed-pose closed-kernel and face separation',oriented_faces=faces)
    if verdict==z.unknown:
        return dict(result,status='open',geometry_certified=False,reason=solver.reason_unknown())
    if verdict==z.unsat:
        return dict(result,status='excluded',geometry_certified=False,reason='exact fixed-pose constraints unsatisfiable')
    return dict(result,status='admissible',geometry_certified=True,**star.evidence(solver.model()))
