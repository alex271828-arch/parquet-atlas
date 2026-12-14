"""Exact shared lengths for the unglued H82 first layer on the pass-five budget.

At each of the five P edges the panel is a triangle (p=x) or Z with its
long base against P (p>x), where x is either spoke of the panel. At each
pentagon corner two consecutive wedge faces join the incoming and outgoing
spokes. Independently each wedge admits exactly one of =, <, >, or free.
The compositions have multiplicities 1,3,3,9. Every admissible comparison
can be realized for arbitrary positive end lengths in the indicated order.

The basal polygon closes precisely when p_j=c+u cos(4*pi*j/5)+v sin(4*pi*j/5).
Rotation of (u,v) gives ten open ordering chambers and ten boundary rays;
a large c gives positive lengths for each ordering. u=v=0 supplies all equal.
"""
from collections import Counter
from itertools import product
from math import prod

from parquet_c5_anchored import OUT, save

MULTIPLICITIES = {'=': 1, '<': 3, '>': 3, '?': 9}
REFLECT = {'<': '>', '>': '<', '=': '=', '?': '?'}


def pentagon_orders():
    """Integer ranks encode weak orders, increasing with length."""
    orders = []
    for phase in range(20):
        # Sample all walls and chambers in steps of pi/10. Point j on the
        # frequency-two circle has phase 8*j in the same units.
        ranks = []
        for i in range(5):
            delta = (8 * i - phase) % 20
            ranks.append(-min(delta, 20 - delta))
        orders.append(tuple(ranks))
    return orders + [(0,) * 5]


def comparisons(corners):
    relation = [[-1] * 5 for _ in corners]  # -1 unreachable, 0 weak, 1 strict.
    for i, sign in enumerate(corners):
        j = (i - 1) % 5
        relation[i][i] = 0
        if sign in ('=', '<'):
            relation[j][i] = int(sign == '<')
        if sign in ('=', '>'):
            relation[i][j] = int(sign == '>')
    for k, i, j in product(range(5), repeat=3):
        a, b = relation[i][k], relation[k][j]
        if min(a, b) >= 0:
            relation[i][j] = max(relation[i][j], min(1, a + b))
    return relation


def outcome(relation, triangles, orders):
    if any(relation[i][i] > 0 for i in range(5)):
        return 'cyclic spoke comparison'
    # p_i can bound another basal edge below only when the triangle gives
    # p_i=x_i. At j, x_j=p_j for T and x_j<p_j for Z. This projects the
    # entire finite partial order onto p; once p is chosen any ordered finite
    # set can be extended to intervening positive x's by interpolation.
    bounds = [(i, j, int(relation[i][j] > 0 or not triangles[j]))
              for i in range(5) for j in range(5)
              if triangles[i] and relation[i][j] >= 0]
    if any(all(p[i] + strict <= p[j] for i, j, strict in bounds) for p in orders):
        return 'positive shared lengths'
    return 'additional pentagon closure failure'


def count():
    indexed = Counter()
    rotation = Counter()
    reflection = Counter()
    orders = pentagon_orders()
    for corners in product(MULTIPLICITIES, repeat=5):
        relation = comparisons(corners)
        for triangles in product((False, True), repeat=5):
            result = outcome(relation, triangles, orders)
            indexed[result] += prod(MULTIPLICITIES[a] for a in corners)
            if len(set(corners)) == len(set(triangles)) == 1:
                rotation[result] += MULTIPLICITIES[corners[0]]
            if all(REFLECT[corners[i]] == corners[-i % 5] and
                   triangles[i] == triangles[(-i - 1) % 5] for i in range(5)):
                # At the fixed corner, mirrored wedge pairs allow one equal
                # composition (T,T) and three free compositions (A,A or Z,Z).
                fixed_corner = 3 if corners[0] == '?' else 1
                reflection[result] += fixed_corner * MULTIPLICITIES[corners[1]] * MULTIPLICITIES[corners[2]]
    fixed_sums = {k: indexed[k] + 4 * rotation[k] + 5 * reflection[k] for k in indexed}
    assert all(v % 10 == 0 for v in fixed_sums.values())
    orbits = {k: v // 10 for k, v in fixed_sums.items()}
    assert sum(indexed.values()) == 2**25 and sum(orbits.values()) == 3359552
    assert orbits['cyclic spoke comparison'] == 6552
    return dict(indexed=indexed, fixed_nontrivial_rotation=rotation,
                fixed_reflection=reflection, orbits=orbits)


if __name__ == '__main__':
    result = count()
    save(OUT / 'parquet-c5-h82-tree-lengths.json.gz', result)
    print(result['orbits'])
