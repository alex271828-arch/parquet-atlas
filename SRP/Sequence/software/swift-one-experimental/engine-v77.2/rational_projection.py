"""Exact rational necessary projections of integral quadratic norm numerators.

Taking the coefficient-field norm may add conjugate-field roots. Squarefree
reduction changes no complex or real zero set. Every original embedding's zero
is retained; all candidates still require the original exact reconstruction.
This helper performs no division by a parameter polynomial and discards no pole.
"""
from time import monotonic
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx
from sympy.polys.domains import QQ


def _resultant_coefficient_norm(polynomial,generator_count,field_modulus):
    terms={}
    for powers,c in polynomial.terms():
        if any(powers[:generator_count]):raise ValueError('Quadratic generators must be eliminated before coefficient norm')
        terms[(int(powers[-2]),int(powers[-1]))]=c
    if not terms:return fmpq_poly(0)
    if field_modulus is None:
        if any(a for a,b in terms):raise ValueError('Rational input has a nonconstant coefficient generator')
        degree=max(b for a,b in terms);cs=[fmpq(0)]*(degree+1)
        for(a,b),c in terms.items():cs[b]=c
        return fmpq_poly(cs)
    R=fmpq_mpoly_ctx.get(['coefficient_generator','parameter'],ordering='lex')
    degree=len(field_modulus)-1
    modulus=R.from_dict({(degree-i,0):fmpq(str(c))for i,c in enumerate(field_modulus)})
    value=R.from_dict(terms).resultant(modulus,0)
    if not value:return fmpq_poly(0)
    cs=[fmpq(0)]*(max(m[1]for m in value.monoms())+1)
    for m,c in value.terms():
        if m[0]:raise ArithmeticError('Coefficient norm retained its field generator')
        cs[int(m[1])]=c
    return fmpq_poly(cs)


def coefficient_norm(polynomial,generator_count,field_modulus):
    """Return a rational necessary norm with the unchanged three-argument API.

    A reduced coefficient-field norm may have smaller multiplicities than the
    full norm, but has precisely the same zero set. Callers use squarefree roots.
    """
    return _coefficient_norm_report(polynomial,generator_count,field_modulus)[0]


def _coefficient_norm_report(polynomial,generator_count,field_modulus):
    degree=1 if field_modulus is None else len(field_modulus)-1
    if 1<=degree<4:
        from rational_projection_matrix import matrix_norm
        result,report=matrix_norm(polynomial,generator_count,field_modulus)
        return result,dict(report,method='ambient_multiplication_matrix',ambient_field_degree=degree)
    from coefficient_subfield import analyze,norm
    # For small fields require a proper subfield: a full-dimensional span
    # returns before coordinate-table work and retains the original norm path.
    cap=degree-1 if degree<=8 else 8
    analysis=analyze(polynomial.terms(),generator_count,field_modulus,max_dimension=cap)
    if analysis['zero']:
        return fmpq_poly(0),dict(method='zero_polynomial',ambient_field_degree=degree)
    if analysis['supported']:
        result,report=norm(analysis)
        return result,dict(report,method='coefficient_subfield_multiplication_matrix',ambient_field_degree=degree,
                           norm_relation='same zero set up to a nonzero rational scalar and positive integer power')
    if degree<=8:
        from rational_projection_matrix import matrix_norm
        result,report=matrix_norm(polynomial,generator_count,field_modulus)
        return result,dict(report,method='ambient_multiplication_matrix',ambient_field_degree=degree,
                           proper_subfield_attempt=analysis['report'])
    # A proven dimension obstruction selects the existing general fallback.
    # Arithmetic exceptions and malformed fields are never swallowed here.
    result=_resultant_coefficient_norm(polynomial,generator_count,field_modulus)
    return result,dict(analysis['report'],method='ambient_resultant',ambient_field_degree=degree)


def squarefree(polynomial):
    if not polynomial:return polynomial
    result=polynomial//polynomial.gcd(polynomial.derivative())
    return result/result.leading_coefficient()


def to_native(polynomial,F):
    """Embed a rational polynomial in the unchanged reconstruction field."""
    return F(F.ring.from_dict({(i,):F.K.convert(QQ(str(c)))for i,c in enumerate(polynomial)if c}))


def project(T,value,progress=lambda *args,**kwargs:None):
    """Return (rational polynomial, rational exceptional factors, metadata)."""
    start=monotonic();modulus=None if T.K.is_QQ else T.K.mod.to_list()
    norm,method=_coefficient_norm_report(value.p,T.count,modulus);progress('coefficient_norm',degree=norm.degree(),method=method,seconds=monotonic()-start)
    polynomial=squarefree(norm);progress('squarefree_projection',degree=polynomial.degree(),seconds=monotonic()-start)
    exceptional=[];exceptional_methods=[]
    for kind,index,p in T.poles:
        raw,exceptional_method=_coefficient_norm_report(p,T.count,modulus)
        if not raw:
            from one_parameter.tower import Singular
            raise Singular('Identically zero exceptional polynomial requires full singular-domain coverage')
        q=squarefree(raw)
        exceptional_methods.append(dict(kind=kind,index=index,degree=q.degree(),projection=exceptional_method))
        if q.degree()>0:exceptional.append((kind,index,q))
    metadata=dict(coefficient_field='QQ',coefficient_norm_already_applied=True,
        integral_numerator_degree=int(value.p.degrees()[-1]),rational_norm_degree=norm.degree(),
        squarefree_degree=polynomial.degree(),exceptional_factors=len(exceptional),seconds=monotonic()-start,
        coefficient_projection=method,exceptional_projections=exceptional_methods,
        conjugate_field_candidates='retained; filter using original exact reconstruction',
        infinity='unchanged rational-circle infinity obligation remains explicit in the original plan')
    return polynomial,exceptional,metadata
