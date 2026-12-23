"""Exact field norms and finite real parameter covers, derived at runtime."""
import sympy as sp
from flint import fmpz_poly, ctx
from .tower import Limit

def rational_norm(poly,K):
    """The resultant includes every conjugate; it cannot lose a real solution."""
    t,z=sp.symbols('t z')
    def rational(x):return sp.Rational(int(x.numerator),int(x.denominator))
    if K.is_QQ:
        expr=sum(rational(c)*t**m[0] for m,c in poly.items())
    else:
        def algebraic(c):
            cs=c.to_list()
            return sum(rational(v)*z**(len(cs)-1-i) for i,v in enumerate(cs))
        expr=sum(algebraic(c)*t**m[0] for m,c in poly.items())
        modulus=sum(rational(c)*z**(len(K.mod.to_list())-1-i) for i,c in enumerate(K.mod.to_list()))
        expr=sp.resultant(expr,modulus,z)
    p=sp.Poly(expr,t,domain=sp.QQ)
    _,p=p.clear_denoms();_,p=p.primitive()
    return fmpz_poly([int(c) for c in reversed(p.all_coeffs())])

def squarefree(p):
    if not p:raise ValueError('identically zero elimination component')
    return p//p.gcd(p.derivative()) if p.degree()>0 else fmpz_poly([1])

def eliminate(T,K,closures):
    nonzero=next((c for c in closures if c['norm']),None)
    if nonzero is None:return dict(status='open',reason='No nonzero closure norm; positive-dimensional or unresolved component')
    T.check();main=squarefree(rational_norm(nonzero['norm'].numer,K));p=main
    poles=[]
    for q in [nonzero['norm'].denom,*T.poles.values()]:
        T.check();r=squarefree(rational_norm(q,K));p=p*(r//p.gcd(r));poles.append([str(x) for x in r])
        if p.degree()>T.max_degree:raise Limit('combined elimination degree allowance')
    return dict(status='finite-cover',polynomial=[str(x) for x in p],degree=p.degree(),
                closure=dict(pair=nonzero['pair'],face=nonzero['face'],stage=nonzero['stage']),
                main_polynomial=[str(x) for x in main],exceptional_polynomials=poles,
                infinity_required=True,quadratic_generators=len(T.relations))

def isolate(data):
    p=fmpz_poly([int(x) for x in data['polynomial']]);roots=p.complex_roots() if p.degree()>0 else []
    if sum(m for _,m in roots)!=p.degree():raise ValueError('incomplete complex-root coverage')
    rows=[dict(t=str(z.real),multiplicity=m) | ({'exact_rational':'0','t':'0'} if p[0]==0 and z.real.contains(0) else {}) for z,m in roots if z.imag.contains(0)]
    rows.sort(key=lambda r:float(__import__('flint').arb(r['t']).mid()))
    # Infinity is never inferred from an affine eliminant's leading coefficient.
    rows.append(dict(infinity=True))
    return dict(parameters=rows,degree=p.degree(),complex_root_count=sum(m for _,m in roots),precision_bits=ctx.prec)
