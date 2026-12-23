"""Exact candidate validation for an implicit closure, without a coverage claim.

Only finite, explicitly supported real-algebraic AST operations are translated.
Numerical residuals play no role in validating the seed. The returned Arb boxes
are outward enclosures of exact validated roots; uniqueness is checked on each
actual returned box by the caller's outward closure contractor.
"""
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import json,re,time
import sympy as S
from flint import arb,ctx
from lifted_closure import Closure,runtime
import constant_rows
from one_parameter.geometry import enclosure


@lru_cache(None)
def exact_scalar(expr):
    """Trusted coefficient expression -> real qqbar, never eval or floats."""
    expr=S.sympify(expr)
    if expr.has(S.Float) or expr.free_symbols:
        raise ValueError('An exact closed algebraic coefficient is required')
    if expr.is_Rational:
        return runtime.A(Fraction(int(expr.p),int(expr.q)))
    if expr.is_Add:
        return sum((exact_scalar(v)for v in expr.args),runtime.A())
    if expr.is_Mul:
        out=runtime.A(1)
        for v in expr.args:out*=exact_scalar(v)
        return out
    if expr.is_Pow:
        base,power=expr.args
        if power==S.Rational(1,2):return exact_scalar(base).sqrt()
        if power.is_Integer:
            n=int(power);value=exact_scalar(base);out=runtime.A(1)
            for _ in range(abs(n)):out*=value
            return out if n>=0 else 1/out
    # The current 3/5-faced input constants simplify exactly to nested roots.
    # Other angles remain unsupported unless SymPy produces such an exact AST.
    if expr.func in (S.cos,S.sin) and (expr.args[0]/S.pi).is_Rational:
        expanded=S.expand_func(expr)
        if expanded!=expr:return exact_scalar(expanded)
    raise ValueError('Unsupported exact coefficient AST: '+str(expr))


class ExactSeedVerifier:
    def __init__(self,model):
        self.model=model;self.system=model.block.coefficient_system();self.R=self.system['ring']
        self.reduced=constant_rows.affine_reduce(self.system['equations'],self.R,self.system['points'])
        if self.reduced['inconsistent'] or self.reduced['active']!=model.active:
            raise ValueError('Closure and exact verifier have different reductions')
        self.active=tuple(model.active);self.scale=exact_scalar(S.sympify(model.block.metadata['euclidean_scale'][1]))
        if self.scale.sign()<=0:raise ValueError('Expected positive fixed gauge scale')
        self.coefficients={};self.variable_map=[]
        for symbol in self.R.symbols:
            match=re.fullmatch(r'v(\d+)_(\d+)',str(symbol))
            if match is None:raise ValueError('Unrecognized raw coordinate variable')
            ordinal,axis=map(int,match.groups());event=model.block.metadata['events'][ordinal]
            if event['kind']not in ('circle','sphere') or axis not in (0,1,2):
                raise ValueError('Raw coordinate variable is not a constructed vertex')
            self.variable_map.append((event['vertex'],axis))
        if [self.variable_map[i]for i in self.active]!=model.variables:
            raise ValueError('Closure coordinate map differs from exact verifier')
        inactive=set(range(self.R.ngens))-set(self.active)
        for p in self.reduced['equations']+self.reduced['reconstruction']+[
                c for point in self.reduced['points'].values()for c in point]:
            if any(any(m[i]for i in inactive)for m in p):
                raise ValueError('Eliminated variable remains in reduced polynomial')

    def coefficient(self,c):
        if c not in self.coefficients:
            self.coefficients[c]=exact_scalar(self.R.domain.to_sympy(c))
        return self.coefficients[c]

    def evaluate(self,p,values):
        result=runtime.A()
        for exponents,c in p.items():
            term=self.coefficient(c)
            for i,n in enumerate(exponents):
                for _ in range(n):term*=values[i]
            result+=term
        return result

    def verify(self,points):
        """Validate all original/reduced equations and exact point reconstruction."""
        needed=set(self.system['points'])
        if not needed<=points.keys():raise ValueError('Candidate omits closure vertices')
        raw=[points[v][axis]/self.scale if axis==1 else points[v][axis]
             for v,axis in self.variable_map]
        for name,polys in [('original',self.system['equations']),('reduced',self.reduced['equations'])]:
            for i,p in enumerate(polys):
                if self.evaluate(p,raw)!=0:
                    raise ValueError('Candidate violates '+name+' equation '+str(i))
        for i,p in enumerate(self.reduced['reconstruction']):
            if self.evaluate(p,raw)!=raw[i]:
                raise ValueError('Candidate violates affine reconstruction '+str(i))
        for v,point in self.reduced['points'].items():
            restored=tuple(self.evaluate(p,raw)*(self.scale if axis==1 else 1)
                           for axis,p in enumerate(point))
            if restored!=points[v]:
                raise ValueError('Candidate point map/gauge mismatch at vertex '+str(v))
        return dict(exact_values=[raw[i]for i in self.active],points=points,
                    original_equations=len(self.system['equations']),
                    reduced_equations=len(self.reduced['equations']),
                    reconstructed_vertices=len(self.reduced['points']))


def verified_seed_boxes(model,poses,*,radius=Fraction(1,1000),reflections=(-1,1),iterations=3):
    """Return actual root-containing boxes, each with an outward uniqueness test.

    A returned item with unique=False is still an exact validated root seed,
    but must not be used as a uniquely isolated root neighbourhood.
    """
    if not isinstance(radius,Fraction):radius=Fraction(radius)
    if radius<=0:raise ValueError('A strictly positive neighbourhood radius is required')
    if any(s not in(-1,1)for s in reflections):raise ValueError('Invalid reflection sign')
    verifier=ExactSeedVerifier(model);results=[]
    rad=arb(radius.numerator)/radius.denominator
    for pose in poses:
        source=runtime.unpack(pose['points'])
        for sign in reflections:
            points={v:(p[0],p[1],sign*p[2])for v,p in source.items()}
            start=time.monotonic();checked=verifier.verify(points)
            exact_balls=[enclosure(v)for v in checked['exact_values']]
            box=[v+arb(0,rad)for v in exact_balls]
            if not all(b.contains(v)for b,v in zip(box,exact_balls)):
                raise ArithmeticError('Constructed seed box failed to contain exact enclosures')
            answer=model.contract(box,iterations=iterations,uniqueness=True)
            if answer['excluded']:
                raise ArithmeticError('Outward contractor excluded an exactly verified root')
            # Keep the original tested box, not an intersection whose containment
            # of a finite-precision exact enclosure might be too tight to verify.
            results.append(dict(id=pose['id'],reflection_z=sign,box=box,
                exact_values=checked['exact_values'],points=points,
                unique=answer.get('unique_in_input')is True,
                contraction=answer.get('contraction'),radius=str(radius),
                original_equations=checked['original_equations'],
                reduced_equations=checked['reduced_equations'],
                reconstructed_vertices=checked['reconstructed_vertices'],
                seconds=time.monotonic()-start))
    return results


