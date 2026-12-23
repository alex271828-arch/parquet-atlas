"""Bind descending ANP coefficient vectors to their exact field embedding.

Descriptors are compared as data, never parsed or evaluated. A mismatch is a
compatibility error, not a geometric exclusion. Legacy checkpoints require a
separate explicit migration under their pinned producer environment.
"""
import sympy as S
from one_parameter import codec as legacy_codec

SCHEMA='pde-coefficient-field-v1'
KEY='coefficient_field'


def descriptor(K):
    if not K.is_QQ and not (K.is_AlgebraicField and K.dom.is_QQ):
        raise ValueError('Only QQ and algebraic extensions of QQ are supported')
    return dict(schema=SCHEMA,base_domain='QQ',
        coefficient_encoding='descending-rational-power-basis',
        degree=1 if K.is_QQ else int(K.mod.degree()),
        modulus=None if K.is_QQ else [[str(c.numerator),str(c.denominator)]for c in K.mod.to_list()],
        primitive_expression=None if K.is_QQ else S.srepr(K.ext.as_expr()))


def check(data,K):
    if not isinstance(data,dict) or KEY not in data:
        raise ValueError('Legacy symbolic checkpoint lacks its coefficient-field binding; explicit compatible migration required')
    expected=descriptor(K)
    if data[KEY]!=expected:
        raise ValueError('Symbolic checkpoint coefficient modulus or primitive embedding changed')
    return expected


def encode(T,K,points,construction,closures,tested,stage):
    return dict(legacy_codec.encode(T,K,points,construction,closures,tested,stage),
                coefficient_field=descriptor(K))


def decode(data,T,K):
    # This must precede coefficient construction and any mutation of T.
    check(data,K)
    return legacy_codec.decode(data,T,K)
