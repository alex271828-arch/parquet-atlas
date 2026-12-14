"""Positive shared lengths for the (3,3) octagon's screened assignments.

Write r_i for the two equal spokes of edge panel i. Its base has length
r_i for a triangle and r_i + z_i, z_i > 0, for a trapezoid. Each of the
five corner words in the screen imposes only an order relation on r.

In the local plane of corner i the incoming side has vector (a,0) and
the outgoing side, traversed towards the seed, b*(-1/2,-sqrt(3)/2).
The other edges must sum to (b/2-a,sqrt(3)*b/2). Its direction sweeps
the open interval (60,180) as a/b increases, passing 120 at a=b.
For the triangle the other edge points at 120. For the two marked
trapezoids their directions span (120,180) or (60,120), respectively.
The (3,6,3,6) and (3,6,6,6,6) words each span the full (60,180).
This proves the exact spoke conditions in RELATION.
"""
from functools import cache

from parquet_mixed_chains import REAL
from parquet_octagon_remaining_screen import PANELS


RELATION = {
    (3, 3, 3): '=',
    (3, 3, 6, 6): '>',
    (3, 6, 6, 3): '<',
    (3, 6, 3, 6): '*',
    (3, 6, 6, 6, 6): '*',
}


@cache
def _strict_halfplanes():
    """Bit masks of subset sums strictly on each side of a line through zero."""
    s = REAL(3).sqrt()
    # Twice the unit vectors on the successive seed edges.
    directions = ((2, 0), (1, s), (0, 2), (-1, s),
                  (-2, 0), (-1, -s), (0, -2), (1, -s))
    vectors = [tuple(sum((p[axis] for i, p in enumerate(directions) if mask >> i & 1),
                         REAL(0)) for axis in (0, 1)) for mask in range(256)]
    assert vectors[255] == (0, 0)
    lines = set()
    for x, y in vectors:
        positive = negative = 0
        for j, (u, v) in enumerate(vectors):
            det = x*v - y*u
            if REAL.gt(det, 0):
                positive |= 1 << j
            elif REAL.lt(det, 0):
                negative |= 1 << j
        if positive or negative:
            lines.add(tuple(sorted((positive, negative))))
    return tuple(sorted(lines))


@cache
def _spoke_generators(relations):
    """Bit mask of the order cone's upper sets, or zero for incompatible strict orders."""
    comparisons = []
    strict = []
    for i, relation in enumerate(relations):
        left, right = 1 << ((i-1) % 8), 1 << i
        if relation in ('=', '<'):
            comparisons.append((left, right))
        if relation in ('=', '>'):
            comparisons.append((right, left))
        if relation in ('<', '>'):
            strict.append((left, right))

    # Weakly increasing r are nonnegative combinations of upper-set
    # indicators, up to adding a constant to each r_i (use level sets).
    upper = [mask for mask in range(256)
             if all(not mask & a or mask & b for a, b in comparisons)]
    if any(not any(bool(mask & a) != bool(mask & b) for mask in upper)
           for a, b in strict):
        return 0
    # Strict r can be written using strictly positive coefficients on all
    # upper sets: subtract a sufficiently small multiple of their sum,
    # decompose the remaining weak order, then restore that multiple.
    # A common positive translation preserves seed closure since its
    # eight edge directions sum to zero.
    return sum(1 << mask for mask in upper)


def shared_lengths(panels, corners):
    """Can the seed and all incident faces close with positive shared lengths?"""
    if len(panels) != 8 or len(corners) != 8 or any(p not in PANELS for p in panels):
        raise ValueError("Expected eight T/Z panels and eight marked corners.")
    generators = _spoke_generators(tuple(RELATION[c] for c in corners))
    if not generators:
        return False
    for i, panel in enumerate(panels):
        if panel == PANELS[1]:
            generators |= 1 << (1 << i)  # independent positive excess z_i

    # In the plane a strictly positive dependence exists iff no linear
    # functional is nonnegative on all generators and positive on some.
    # A supporting line may be taken along a generator. For a single
    # ray choose any nonparallel line from the full direction catalogue.
    return all(bool(generators & pos) == bool(generators & neg)
               for pos, neg in _strict_halfplanes())
