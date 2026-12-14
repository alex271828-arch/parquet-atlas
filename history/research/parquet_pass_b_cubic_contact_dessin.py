"""An explicit degree-three Galois orbit meeting the contact catalogue at NABDbd.

Write u^3=3. Poles of orders 3 and 9 fix 0 and infinity. The map is
beta(x)=1-P(x)^2/(k^2*x^3), with P and k obtained from the factorization
h(y)=P(y^2)+k*y^3 below. Its zeros are the squares of the roots of h.
"""
import networkx as nx
from sympy import Poly, Rational, minimal_polynomial, symbols

from parquet_pass_b_contact_dessins import (
    canonical_permutations, cycle_lengths, host_graph, induced_dessin, LABELS
)


def algebraic_certificate():
    x, y, r = symbols('x y r')
    u = 3 ** Rational(1, 3)
    def polynomial(expr, variable):
        return Poly(expr, variable, extension=u)

    b = (2 - 9*u - 7*u**2)/20
    c = u - 1
    d = (12 - 9*u + 3*u**2)/20
    f = -3*b
    h = polynomial((y**2 + y + b)**3 * (y**2 + c*y + d)**2
                   * (y**2 - (3 + 2*c)*y + f), y)
    k = h.nth(3)
    assert k != 0 and all(h.nth(i) == 0 for i in (1, 5, 7, 9, 11))
    P = polynomial(sum(h.nth(2*i)*x**i for i in range(7)), x)
    A = polynomial((x+b)**2 - x, x)
    B = polynomial((x+d)**2 - c**2*x, x)
    C = polynomial((x+f)**2 - (3 + 2*c)**2*x, x)
    denominator = polynomial(k**2*x**3, x)
    assert P**2 - denominator == A**3 * B**2 * C
    for fibre in (P, A*B*C):
        assert fibre.degree() == 6 and fibre.is_sqf and fibre.nth(0) != 0
    # beta has degree 12. These fibres account for 6,6,10 ramification
    # increments. Their sum is 2*12-2, excluding any other branch points.

    # In any normalization putting the distinct poles at 0 and infinity,
    # scaling x multiplies the sums of the roots of A and B equally.
    ratio = B.nth(1) / A.nth(1)
    invariant = Poly(minimal_polynomial(ratio, r), r)
    assert invariant.monic() == Poly(25*r**3 - 60*r**2 + 489*r + 46, r).monic()
    # This invariant generates Q(u), so all three embeddings are inequivalent.
    return invariant.as_expr()


def involutions(darts):
    """Enumerate all partitions of the darts into unordered white-vertex pairs."""
    if not darts:
        yield []
        return
    d = darts[0]
    for i in range(1, len(darts)):
        for remaining in involutions(darts[1:i] + darts[i+1:]):
            yield [(d, darts[i]), *remaining]


def orbit_for_passport():
    # Fix the first branch permutation with the prescribed black valencies.
    turn = []
    for n in (1, 1, 2, 2, 3, 3):
        offset = len(turn)
        turn.extend(offset + (i+1) % n for i in range(n))
    dessins = set()
    checks = 0
    for pairs in involutions(tuple(range(12))):
        checks += 1
        flip = [0] * 12
        for i, j in pairs:
            flip[i], flip[j] = j, i
        if cycle_lengths([turn[flip[i]] for i in range(12)]) != (3, 9):
            continue
        visited = {0}
        pending = [0]
        while pending:
            d = pending.pop()
            for neighbour in (turn[d], flip[d]):
                if neighbour not in visited:
                    pending.append(neighbour)
                    visited.add(neighbour)
        if len(visited) == 12:
            dessins.add(canonical_permutations(turn, flip))
    assert checks == 10395 and len(dessins) == 3
    return dessins


def underlying_graph(code):
    turn, flip = zip(*code)
    vertex_of = {}
    for root in range(len(turn)):
        d = root
        while d not in vertex_of:
            vertex_of[d] = root
            d = turn[d]
    graph = nx.Graph()
    graph.add_edges_from((vertex_of[d], vertex_of[opposite])
                         for d, opposite in enumerate(flip) if d < opposite)
    return graph


def verify():
    cubic = algebraic_certificate()
    drawings = orbit_for_passport()
    _, host = nx.check_planarity(nx.Graph(host_graph().get_edgelist()))
    _, dessin, mirror = induced_dessin(host, [LABELS.index(s) for s in 'NABDbd'])
    assert dessin != mirror and {dessin, mirror} <= drawings
    real, = drawings - {dessin, mirror}
    triangle = [(0, 1), (1, 2), (2, 0)]
    tails = nx.Graph(triangle + [(0, 3), (1, 4), (4, 5)])
    fork = nx.Graph(triangle + [(0, 3), (3, 4), (3, 5)])
    assert nx.is_isomorphic(underlying_graph(dessin), tails)
    assert nx.is_isomorphic(underlying_graph(real), fork)
    print('All 10,395 pairings tested. Three oriented dessins, one Galois orbit.')
    print('Two atlas embeddings have distinct tails; the real conjugate carries a fork.')
    print('Moduli field Q(cube root of 3); invariant polynomial:', cubic)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    verify()
