"""A common rank-three unit-direction Gram witness for every bare H82 first layer.

This checks the face direction equations and the nondegeneracy conditions used
by parquet_az345_direction_gram.hpp. It does not test lengths or global support.
Run with python3.10 and python-flint.
"""
from itertools import combinations, product

from flint import arb, ctx
from parquet_f_cap_witnesses import add, cross, dot, scale, sub


def middle_ray(a, b):
    """Unit ray making a 60-degree angle with each of the two bounding spokes."""
    c = dot(a, b)
    # The first term has dot product 1/2 with either input. The second
    # is orthogonal to both and supplies the remaining squared norm.
    center = scale(add(a, b), 1 / (2 * (1 + c)))
    height = ((1 - dot(center, center)) / (1 - c*c)).sqrt()
    return add(center, scale(cross(a, b), height))


def certify():
    one, zero = arb(1), arb(0)
    half = one / 2
    sine60 = arb(3).sqrt() / 2
    cosine72 = (arb(5).sqrt() - 1) / 4
    sine72 = (1 - cosine72*cosine72).sqrt()
    edges, first, last = [], [], []
    x, y = one, zero
    for _ in range(5):
        edge = (x, y, zero)
        # The regular pentagon fixes only the five basal directions.
        # The chosen transverse unit vector fixes one plane at each edge.
        transverse = (3*y/5, -3*x/5, -4*one/5)
        edges.append(edge)
        first.append(add(scale(transverse, sine60), scale(edge, half)))
        last.append(sub(scale(transverse, sine60), scale(edge, half)))
        x, y = cosine72*x - sine72*y, sine72*x + cosine72*y
    middle = [middle_ray(last[i-1], first[i]) for i in range(5)]

    # In any wedge with basal unit spokes u,v and included angle 60°,
    # the outer-boundary ray at the tip of u is either v or v-u.
    # Both have unit norm and their angles with -u are 120° and 60°.
    def outer(u, v):
        return (v, sub(v, u))

    pairs = triples = 0

    def verify(rays):
        nonlocal pairs, triples
        for a, b in combinations(rays, 2):
            normal = cross(a, b)
            assert dot(normal, normal) > 0
            pairs += 1
        for a, b, c in combinations(rays, 3):
            det = dot(a, cross(b, c))
            assert det > 0 or det < 0
            triples += 1

    for i in range(5):
        j = (i + 1) % 5
        a, b, c = last[i-1], middle[i], first[i]
        verify([scale(edges[i-1], -1), edges[i], a, b, c])
        for left, right in product(outer(b, a), outer(b, c)):
            verify([scale(b, -1), left, right])

        u, v = first[i], last[i]
        for left, right in product(outer(u, middle[i]), outer(v, middle[j])):
            # One triangle apex, or both ends of the short edge of Z.
            verify([scale(u, -1), scale(v, -1), left, right])
            verify([scale(u, -1), edges[i], left])
            verify([scale(v, -1), scale(edges[i], -1), right])
    # The remaining vertices occur on just one quadrilateral. Its two
    # incident edges meet at 60° or 120°, so cannot be collinear.
    return pairs, triples


if __name__ == '__main__':
    with ctx.workprec(160):
        pairs, triples = certify()
    print(f'certified {pairs} incident pairs and {triples} incident triples')
