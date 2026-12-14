"""Degree-three/four belts and first layers on A=(4,12^2,4,12^4).

Run with python3.10 research/parquet_right_octagon_belts.py.
Both runs of 150-degree seed angles have even length. Each run exposes
the same end sector and fold on its two edges abutting a right angle.
"""
import json
from itertools import combinations_with_replacement

from flint import ctx

from parquet_belt_analysis import analyze_document
from parquet_decagon_belts import Q, compatible, in_open
from parquet_face_domains import canonical_face, get_catalogue, relabel
from parquet_hp_window import quad_domain
from parquet_mixed_chains import four_states, tri_cos
from parquet_nonagon_333_layers import FACE as NONAGON, RETIRED as BEFORE_NONAGON
from parquet_trivalent_ring import LABELS, stars, transitions
from parquet_trivalent_survey import move_pattern


FACE = (4, 12, 12, 4, 12, 12, 12, 12)
RETIRED = BEFORE_NONAGON | {canonical_face(NONAGON)}


def admissible_arm_joins():
    """Return the unoriented joins of the short and long runs at a 90-degree vertex."""
    catalogue = get_catalogue(RETIRED)
    with ctx.workprec(192):
        # A 150-degree corner has at most three additional sectors. In a
        # trivalent star each is strictly below 150 degrees, hence at most label 11.
        assert four_states(12) == [Q]
        bounds = quad_domain(12, Q)
        tri = transitions(12, 12, True, catalogue)
        assert len(tri) == 17 and all(nexts == [s[::-1]] for s, nexts in tri.items())
        assert all(not in_open(tri_cos(12, *s, True), bounds)
                   for s in stars(12) if catalogue.admits_edge(3, s[0]))
        # Thus every run is wholly trivalent or wholly quadrivalent. Two
        # consecutive Q transfers cancel, as do two reversals of a trivalent star.
        arms = tuple(tri) + (Q,)
        folds = {s: tri_cos(12, *s, True) for s in tri}
        folds[Q] = None
        # The residual face words bound the two end sectors at a trivalent
        # 90-degree corner. At a quadrivalent one every angle is below 150 degrees.
        assert all(catalogue.neighbors(arm[0]) <= set(LABELS) for arm in arms)
        states = stars(4) + four_states(4)
        joins = []
        for left, right in combinations_with_replacement(arms, 2):
            for state in states:
                if (catalogue.admits_edge(left[0], state[0])
                        and catalogue.admits_edge(state[-1], right[0])
                        and compatible(state, folds[left], folds[right], bounds, seed=4)):
                    joins.append((left, state, right))
        return joins


def certify():
    joins = admissible_arm_joins()
    # For each pair of arms the shared join is unique. Reversing it at
    # the other 90-degree corner matches the same fold even on a free arm.
    assert len({(a, b) for a, _, b in joins}) == len(joins)
    group = [(i, d) for i in range(len(FACE)) for d in (-1, 1) if relabel(FACE, i, d) == FACE]
    belts = set()
    for left, state, right in joins:
        for a, s, b in ((left, state, right), (right, state[::-1], left)):
            belt = (s,) + (b, b[::-1]) + (s[::-1],) + (a, a[::-1])*2
            belts.add(min(move_pattern(belt, i, d) for i, d in group))
    rows = []
    for belt in sorted(belts):
        report = analyze_document({'seed': FACE, 'corner_states': belt,
                                   'excluded_face_words': RETIRED})
        rows.append({key: report[key] for key in ('corner_states', 'raw_after_exclusions',
                     'after_outer_links', 'after_positive_lengths', 'survivors')})
    return {'seed': FACE, 'excluded_face_words': sorted(RETIRED), 'maximum_seed_degree': 4,
            'admissible_arm_joins': joins, 'belts_up_to_symmetry': len(belts), 'belts': rows}


if __name__ == '__main__':
    print(json.dumps(certify(), indent=2))
