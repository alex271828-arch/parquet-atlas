"""Finite-cover adapter retaining poles and infinity without repeated field norms.

Drop-in replacement for one_parameter.eliminate.eliminate. Reconstruction stays
in the original number field. Rational markers are validated against every
coefficient; unmarked rational pole polynomials also avoid a redundant norm.
"""
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpz_poly
from rational_projection import coefficient_norm


def rational_norm(poly,K,required_rational=False):
    terms={};rational=True
    for monomial,c in poly.items():
        coefficients=[c]if K.is_QQ else c.to_list()
        if len(coefficients)>1:rational=False
        for i,value in enumerate(coefficients):
            if value:terms[(len(coefficients)-1-i,monomial[0])]=fmpq(str(value))
    if required_rational and not rational:raise ValueError('Rational projection marker has nonrational coefficients')
    R=fmpq_mpoly_ctx.get(['coefficient_generator','parameter'],ordering='lex')
    value=coefficient_norm(R.from_dict(terms),0,None if rational else K.mod.to_list())
    integer=value.numer()
    if integer:integer=integer//integer.content()
    if integer and integer.leading_coefficient()<0:integer=-integer
    return integer,rational


def squarefree(p):
    if not p:raise ValueError('Identically zero elimination component')
    result=p//p.gcd(p.derivative())if p.degree()>0 else fmpz_poly([1])
    if result.leading_coefficient()<0:result=-result
    return result


def eliminate(T,K,closures):
    closure=next((c for c in closures if c['norm']),None)
    if closure is None:return dict(status='open',reason='No nonzero closure norm; positive-dimensional or unresolved component')
    marker=closure.get('norm_field')=='QQ' or closure.get('coefficient_norm_already_applied',False)
    T.check();raw,was_rational=rational_norm(closure['norm'].numer,K,required_rational=marker);main=squarefree(raw);p=main;skipped=int(was_rational);exceptional=[]
    for index,q in enumerate([closure['norm'].denom,*T.poles.values()]):
        T.check();raw,was_rational=rational_norm(q,K,required_rational=marker and index==0);skipped+=int(was_rational);r=squarefree(raw)
        p=p*(r//p.gcd(r));exceptional.append([str(x)for x in r])
        # A final univariate candidate cover is not an arithmetic intermediate.
        # T.check above still enforces time; original poles/infinity are kept.
    return dict(status='finite-cover',polynomial=[str(x)for x in p],degree=p.degree(),
        closure=dict(pair=closure['pair'],face=closure['face'],stage=closure['stage']),main_polynomial=[str(x)for x in main],
        exceptional_polynomials=exceptional,infinity_required=True,quadratic_generators=len(T.relations),
        rational_projection_marker=bool(marker),redundant_coefficient_norms_skipped=skipped)
