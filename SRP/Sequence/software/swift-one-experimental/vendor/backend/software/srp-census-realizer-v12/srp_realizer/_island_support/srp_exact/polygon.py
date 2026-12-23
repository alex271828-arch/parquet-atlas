"""Exact metric and coordinate formulas shared by every regular-face solver."""
from functools import lru_cache
import sympy as S


@lru_cache(maxsize=4096)
def chord_squared(n, separation):
    k = min(separation % n, (-separation) % n)
    if k == 0:
        return S.Integer(0)
    if k == 1:
        return S.Integer(1)
    cosine = S.cos(2*S.pi/n)
    return S.expand(k + 2*sum((k-j)*S.chebyshevt(j, cosine) for j in range(1,k)))


@lru_cache(maxsize=256)
def edge_transverse_coefficients(n):
    """Vertices in the edge/transverse frame, avoiding division by sin(theta)."""
    cosine = S.cos(2*S.pi/n)
    return tuple((S.expand(sum((S.chebyshevt(k, cosine) for k in range(j)), S.Integer(0))),
                  S.expand(sum((S.chebyshevu(k-1, cosine) for k in range(1,j)), S.Integer(0))))
                 for j in range(n))


@lru_cache(maxsize=256)
def polygon_coefficients(n):
    """Interior vertices in the two adjacent unit-edge frame at a corner."""
    cosine = S.cos(2*S.pi/n)
    return tuple((y, S.expand(x + y*cosine))
                 for x,y in edge_transverse_coefficients(n)[1:-1])


def gauge_polygon(face):
    n = len(face)
    radius = 1/(2*S.sin(S.pi/n))
    return {v: (S.simplify(radius*(S.cos(2*S.pi*j/n)-1)),
                S.simplify(radius*S.sin(2*S.pi*j/n)), S.Integer(0))
            for j,v in enumerate(face)}
