"""Count the H82 length-feasible layers with adjacent forced trivalent triangle tips.

At a triangle panel tip, two obtuse wedge angles give a visible 300-degree
fan. Any further face uses at least 60 degrees, so positive curvature forces
the two free rim edges to meet. The completed (60,120,120) star gives cosine
-1/3 along each triangle-to-wedge spoke.

If two such panels meet at a basal vertex, write m for its middle unit spoke.
The two basal rays u,v at 108 degrees both satisfy u.m=v.m=0 by the
three-ray Gram identity. A panel spoke has inner product 1/2 with m and
with its basal ray, hence its components in an orthonormal frame at that
ray are (1/2,+/-sqrt(1/2),1/2). The panel's supporting plane forces its
projection to the exterior side of the basal ray (the other basal ray and
m lie on the same side of that panel). In the plane perpendicular to m,
the ordered four rays therefore have gaps a,108,a,252-2a degrees,
a=atan(sqrt(2)) between 45 and 90 degrees. No gap is 180 degrees or more.
This contradicts the supporting plane exposing the extreme edge m.
"""
import argparse
import json
from collections import Counter
from itertools import product

from parquet_c5_h82_tree_lengths import comparisons, outcome, pentagon_orders


# Both at the left and at the right of a corner, label one wedge by the
# comparison of its PANEL spoke x to its MIDDLE spoke m. T,A give =,?.
# Along a Z leg the far corner is obtuse and x<m (m is its long base).
# Along a Z long base the far corner is acute and x>m.
WEDGES = ('=', '?', '<', '>')
OBTUSE = {'?', '<'}
RELATIONS = ('=', '?', '<', '>')
REVERSE = {'=': '=', '?': '?', '<': '>', '>': '<'}


def corner_relation(left, right):
    """Eliminate m from x_previous : m and x_next : m."""
    second = REVERSE[right]
    if left == '=':
        return second
    if second == '=' or left == second:
        return left
    return '?'


def wedge_profiles():
    """Count assignments fixed by the identity, one rotation, and one mirror."""
    corners = list(product(WEDGES, repeat=2))
    relations = [RELATIONS.index(corner_relation(a, b)) for a, b in corners]
    has_left = [a in OBTUSE for a, _ in corners]
    has_right = [b in OBTUSE for _, b in corners]
    mirror = [corners.index((b, a)) for a, b in corners]
    total, rotation, reflection = Counter(), Counter(), Counter()
    for c in product(range(16), repeat=5):
        code = sum(relations[j] << (2*i) for i, j in enumerate(c))
        mask = sum(1 << i for i in range(5) if has_right[c[i]] and has_left[c[(i+1) % 5]])
        key = (code, mask)
        total[key] += 1
        if all(j == c[0] for j in c):
            rotation[key] += 1
        if all(c[i] == mirror[c[-i % 5]] for i in range(5)):
            reflection[key] += 1
    return total, rotation, reflection


def count():
    p_orders = pentagon_orders()
    fixed = [Counter(), Counter(), Counter()]
    profiles = wedge_profiles()
    for code in range(4**5):
        rel = comparisons(tuple(RELATIONS[(code >> (2*i)) & 3] for i in range(5)))
        for panel in range(32):
            triangles = tuple(bool(panel >> i & 1) for i in range(5))
            if outcome(rel, triangles, p_orders) != 'positive shared lengths':
                continue
            groups_fixed = (True, panel in (0, 31),
                            all(triangles[i] == triangles[(-i-1) % 5] for i in range(5)))
            for mask in range(32):
                forced = mask & panel
                shifted = (forced << 1 & 31) | (forced >> 4)
                verdict = 'adjacent_forced_tips' if forced & shifted else 'no_adjacent_forced_tips'
                for table, enabled, recorded in zip(profiles, groups_fixed, fixed):
                    if enabled:
                        recorded[verdict] += table[code, mask]
    counts = {}
    for key in fixed[0]:
        weighted = fixed[0][key] + 4*fixed[1][key] + 5*fixed[2][key]
        assert weighted % 10 == 0
        counts[key] = weighted // 10
    assert sum(counts.values()) == 3177130
    return dict(orbits=counts, indexed=fixed[0], fixed_by_rotation=fixed[1], fixed_by_reflection=fixed[2])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    print(json.dumps(count(), indent=2))
