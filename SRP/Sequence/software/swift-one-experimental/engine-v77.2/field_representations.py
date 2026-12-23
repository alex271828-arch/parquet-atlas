"""Checked batch representations in an unchanged AlgebraicField embedding.

The installed SymPy primitive_element(ex=True) contract returns descending
power-basis representations in input order. Its primitive element can differ
from AlgebraicField's ex=False construction: both exact root expression and
exact modulus must match before any representation is used.
"""
from time import monotonic
from sympy import Add, sympify
from sympy.polys.numberfields import primitive_element
from sympy.polys.polyerrors import BasePolynomialError


def checked(K,generators,*,builder=primitive_element):
    start=monotonic();generators=tuple(generators)
    report=dict(generators=len(generators),field_degree=1 if K.is_QQ else K.mod.degree(),matched=False,
                root_expression_equal=False,modulus_equal=False)
    def finish(cache,reason):
        report.update(reason=reason,seconds=monotonic()-start,cached=len(cache));return cache,report
    if K.is_QQ or not generators:return finish({},'rational field or empty generator list')
    try:
        polynomial,combination,representations=builder(generators,ex=True,polys=True)
        if len(combination)!=len(generators)or len(representations)!=len(generators):
            return finish({},'generator/representation association length mismatch')
        theta=Add(*(sympify(c)*g for c,g in zip(combination,generators)))
        report['root_expression_equal']=theta==K.ext.as_expr()
        coefficients=[K.dom.from_sympy(c)for c in polynomial.all_coeffs()]
        report['modulus_equal']=coefficients==K.mod.to_list()
        if not report['root_expression_equal']or not report['modulus_equal']:
            return finish({},'primitive expression or exact modulus differs; unchanged conversion required')
        cache={}
        for expression,representation in zip(generators,representations):
            value=K([K.dom.convert(c)for c in representation])
            if expression in cache and cache[expression]!=value:
                return finish({},'repeated generator has inconsistent representations')
            cache[expression]=value
        report['matched']=True
        return finish(cache,'same exact primitive expression and modulus')
    except (BasePolynomialError,NotImplementedError,ValueError,TypeError)as error:
        return finish({},type(error).__name__+': unsupported batch representation; unchanged conversion required')


def convert(K,expression,cache):
    """Unknown expressions and failed gates retain the original conversion."""
    if expression in cache:return cache[expression]
    return K.from_sympy(expression)
