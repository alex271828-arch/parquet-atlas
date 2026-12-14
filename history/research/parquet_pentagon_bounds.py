"""Local label bound and pre-dihedral census for P=(3,12,4,4,12).

Run with python3.10 research/parquet_pentagon_bounds.py. A state lists the
other sectors at a seed vertex, in order from incoming to outgoing seed edge.
All counts already omit the previously classified nonconstant face words.
"""

import json
from collections import Counter
from functools import cache
from itertools import product
from math import lcm

from parquet_face_domains import FACES, canonical_face, get_catalogue
from parquet_hp_window import quad_domain
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_right_octagon_belts import FACE as RIGHT_OCTAGON, RETIRED as BEFORE_RIGHT_OCTAGON


FACE = (3, 12, 4, 4, 12)
RETIRED = frozenset(BEFORE_RIGHT_OCTAGON) | {canonical_face(RIGHT_OCTAGON)}
MAX_LABEL = 12
LABELS = range(3, MAX_LABEL + 1)
DEN = lcm(*LABELS)
ANGLES = {n: DEN - 2 * (DEN // n) for n in LABELS}


@cache
def incoming_folds(label, state):
    if len(state) == 2:
        x = tri_cos(label, *state, True)
        return x, x
    if len(state) == 4:
        # Conservative first screen: impose no pentagonal-link restriction.
        return REAL(-1), REAL(1)
    return quad_domain(label, state)


def overlap(first, second):
    """Intersect singleton folds and open intervals for strict convex links."""
    a, b = first
    c, d = second
    if a == b:
        return a == c if c == d else REAL.lt(c, a) and REAL.lt(a, d)
    if c == d:
        return REAL.lt(a, c) and REAL.lt(c, b)
    return REAL.lt(a, d) and REAL.lt(c, b)


def corner_states(f):
    """Positive defect and strict spherical side inequalities for degrees 3..5."""
    states = []
    for degree in (3, 4, 5):
        for state in product(LABELS, repeat=degree - 1):
            angles = [ANGLES[n] for n in (f, *state)]
            if 2 * max(angles) < sum(angles) < 2 * DEN:
                states.append(state)
    return states


def certify_label_bound():
    """Prove the cutoff for all labels in the five stars, including interior sectors."""
    catalogue = get_catalogue(RETIRED)
    # With minimum sector 60 degrees, positive defect rules out degree six.
    # At a 150-degree corner even a trivalent link cannot have another
    # angle >=150 degrees. Thus corner_states(12) is complete independently
    # of the cutoff now being proved.
    twelve = corner_states(12)
    tri = [s for s in twelve if len(s) == 2]
    quad = [s for s in twelve if len(s) == 3]
    assert len(tri) == 17 and quad == [(3, 3, 3)]
    assert all(len(s) < 4 for s in twelve)
    folds = [tri_cos(12, a, b, True) for a, b in tri]
    folds.extend(quad_domain(12, quad[0]))
    cos162, sin18 = trig(20, True)
    assert all(REAL.lt(cos162, x) and REAL.lt(x, -cos162) for x in folds)

    # A label n>12 belongs only to a constant residual face. On a seed
    # edge it must therefore occur at both ends. Every edge except 4--4
    # meets a 150-degree corner. On 4--4, a right corner adjoining
    # alpha_n>150 is trivalent. Its other sector is strictly between
    # 60 and 120 degrees by the spherical triangle inequality and defect.
    # It is therefore a 4 or 5 and meets the same label at the 12 corner.
    assert all(max(word) <= MAX_LABEL for word in FACES
               if canonical_face(word) not in RETIRED)
    allowed_at_twelve = {n for s in twelve for n in s}
    assert all(catalogue.neighbors(k) & allowed_at_twelve == {k} for k in (4, 5))
    joins = [s for s in tri if s[0] in (4, 5)]
    assert set(joins) == {(4, 4), (4, 5), (5, 3), (5, 4)}
    cos150 = trig(12, True)[0]
    assert all(REAL.gt(tri_cos(12, k, other, True), cos150) for k, other in joins)
    # Those folds are <150. Seen from the right corner, the same cosine
    # would be cos(alpha_n)/sin(alpha_k) <= cos(alpha_n), a contradiction.

    # Off a seed edge, such a sector needs degree at least four. The
    # only possibility by defect is (3,n,3) at the 60-degree corner.
    # Both rays bounding the n-sector make 60 degrees with their seed
    # edges and have height > m = sin(60)sin(18) on the unit sphere,
    # from the bounds on both adjacent 150-degree links. Their angular
    # distance is <= 2 arccos(m), strictly less than 150 degrees.
    min_height = trig(3, True)[1] * sin18
    cos75 = ((1 + cos150) / 2).sqrt()
    assert REAL.gt(min_height, cos75)
    return MAX_LABEL


def pre_fold_counts():
    """Count angle rings passing the sector and residual panel-word tests."""
    catalogue = get_catalogue(RETIRED)
    stars = {f: corner_states(f) for f in set(FACE)}
    local = {f: dict(sorted(Counter(len(s) + 1 for s in options).items()))
             for f, options in sorted(stars.items())}
    rows = {}
    for degree in (3, 4, 5):
        domains = {f: [s for s in options if len(s) < degree] for f, options in stars.items()}

        def append_vertex(paths, f):
            result = Counter()
            for right, multiplicity in paths.items():
                for state in domains[f]:
                    if catalogue.admits_edge(right, state[0]):
                        result[state[-1]] += multiplicity
            return result

        oriented = fixed = 0
        for start in domains[3]:
            paths = Counter({start[-1]: 1})
            for f in (12, 4):
                paths = append_vertex(paths, f)
            # Reflection fixes the 3 corner and bisects 4--4. The labels
            # across the bisected edge agree, hence always admit a panel.
            if start == start[::-1]:
                fixed += sum(paths.values())
            for f in (4, 12):
                paths = append_vertex(paths, f)
            oriented += sum(n for right, n in paths.items() if catalogue.admits_edge(right, start[0]))
        assert (oriented + fixed) % 2 == 0
        rows[degree] = dict(oriented=oriented, reflection_fixed=fixed,
                            up_to_reflection=(oriented + fixed) // 2)
    return {"corner_states_by_degree": local, "by_maximum_allowed_degree": rows}


def certify():
    return {"seed": FACE, "maximum_local_label": certify_label_bound(), **pre_fold_counts()}


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
