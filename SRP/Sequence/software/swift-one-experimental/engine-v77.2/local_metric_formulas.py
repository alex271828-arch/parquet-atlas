"""Exact regular-polygon constants; unchanged shared geometric formulas."""
from functools import lru_cache
import sympy as S


@lru_cache(None)
def polygon(n):
    return tuple((S.simplify(sum(S.cos(2*S.pi*k/n) for k in range(j))),
                  S.simplify(sum(S.sin(2*S.pi*k/n) for k in range(j)))) for j in range(n))



@lru_cache(None)
def chord_value(n,k):
    return S.simplify((S.sin(S.pi*k/n)/S.sin(S.pi/n))**2)



@lru_cache(None)
def affine_weights(n, anchors):
    panel=polygon(n)
    matrix=S.Matrix([[1,1,1],[panel[i][0] for i in anchors],[panel[i][1] for i in anchors]])
    inverse=matrix.inv().applyfunc(S.simplify)
    return tuple(tuple(S.simplify(x) for x in inverse*S.Matrix([1,*p])) for p in panel)

