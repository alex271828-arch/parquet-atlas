"""Angular belts of degree at most four and first layers of W=(3,12,12,6,6,12,12)."""
import json
from itertools import product

from flint import ctx

from parquet_belt_analysis import analyze_document
from parquet_face_domains import canonical_face, get_catalogue
from parquet_hp_window import quad_domain
from parquet_k_belts import Q
from parquet_layer_belts import _fold
from parquet_mixed_chains import REAL, Undecided, fold_steps, four_states, tri_cos, trig
from parquet_symmetric_hexagon_belts import FACE as S, RETIRED as BEFORE_S, arm_joins
from parquet_trivalent_ring import stars

FACE = (3, 12, 12, 6, 6, 12, 12)
RETIRED = BEFORE_S | {canonical_face(S)}
MAX_LABEL = 23
R = (4, 4)
T = (3, 3, 3)
Z = (3, 3, 6, 6)


def check_central_edge_bound():
    # An n>12 sector on a seed edge belongs to a constant face. Only the
    # 6--6 edge avoids a 150-degree end, and both 6 corners must then have
    # the other sectors 3 and n. The 6--12 edge fold cosine, viewed from
    # the 6, is (4*cos(alpha_n)+1)/3. For n>=24 this is below every
    # 150-degree fold. The separate acute angle bound is checked in arm_joins.
    limit = (4 * trig(24, True)[0] + 1) / 3
    assert all(REAL.gt(tri_cos(12, *state, True), limit) for state in stars(12))
    assert REAL.gt(quad_domain(12, Q)[0], limit)


def shoulder_options(arm, incoming, catalogue):
    """Read a 120-degree state from its 6--12 edge to the common 6--6 edge."""
    options = []
    for state in stars(6) + four_states(6):
        if max(state) > MAX_LABEL or not catalogue.admits_edge(arm[0], state[0]):
            continue
        if len(state) == 2:
            if not tri_cos(6, *state, False).overlaps(_fold(incoming, False)):
                continue
            if tri_cos(6, *state, True) != _fold(incoming, True):
                continue
            outgoing = (6, state, ())
        else:
            seed, anchor, path = incoming
            outgoing = (seed, anchor, path + ((6, state),))
            try:
                folds = fold_steps(*outgoing, False)
            except Undecided:
                folds = fold_steps(*outgoing, True)
            if folds is None:
                continue
        options.append((state, outgoing))
    return options


def angular_belts(catalogue):
    check_central_edge_bound()
    # S has the same local sequence 12,12,3,12,12 as W. Re-enumerate
    # its acute joins in W's residual dictionary, irrespective of the
    # rest of either face. None of the joins connects two variable arms.
    joins, _ = arm_joins(RETIRED)
    expected = {
        (R, R): [R], ((3, 8), Q): [Q],
        ((3, 10), Q): [(3, 3, 6), (3, 3, 12)],
        ((3, 11), Q): [(3, 3, 6), (3, 3, 12), (3, 4, 3)],
    }
    assert joins == expected
    belts = []
    rows = []
    for (left, right), states in sorted(joins.items()):
        x = (12, left[::-1], ())
        left_options = shoulder_options(left, x, catalogue)
        for state in states:
            # Both ends of a run expose the same fold. For the variable
            # right arm this fold is prescribed by the acute link.
            y = (12, left[::-1], ((3, state),)) if right == Q else x
            right_options = shoulder_options(right, y, catalogue)
            pairs = []
            matches = []
            for (lstate, lfold), (rstate, rfold) in product(left_options, right_options):
                if left == right and lstate > rstate:
                    continue
                if not catalogue.admits_edge(lstate[-1], rstate[-1]):
                    continue
                pairs.append((lstate, rstate))
                left_cos, right_cos = _fold(lfold, False), _fold(rfold, False)
                if not left_cos.overlaps(right_cos):
                    assert 50 * abs(left_cos - right_cos) > 1
                    continue
                if _fold(lfold, True) == _fold(rfold, True):
                    matches.append((lstate, rstate))
                    belts.append((state, right, right[::-1], rstate, lstate[::-1],
                                  left, left[::-1]))
            rows.append({'arms': (left, right), 'acute_state': state,
                         'shoulder_pairs_before_dihedral_match': pairs,
                         'matching_shoulder_pairs': matches})
    assert set(belts) == {(R,)*7, (R, R, R, (4,3,3), (3,3,4), R, R)}
    return rows, sorted(belts)


def census():
    with ctx.workprec(192):
        catalogue = get_catalogue(RETIRED)
        joins, belts = angular_belts(catalogue)
        rows = []
        for belt in belts:
            data = analyze_document({'seed': FACE, 'corner_states': belt,
                                     'excluded_face_words': RETIRED})
            keys = ('corner_states', 'raw_after_exclusions', 'after_outer_links',
                    'after_positive_lengths', 'survivors')
            record = {k: data[k] for k in keys}
            folded = len(belt[3]) == 3
            counts = tuple(record[k]['up_to_symmetry'] for k in keys[1:4])
            assert counts == ((42,5,4) if folded else (1,1,1))
            if folded:
                expected = {(center, corner) for center, corner in product((T,Z),repeat=2)}
                seen = set()
                for case in record['survivors']:
                    edges, corners = case['edge_words'], case['corner_words']
                    assert all(w == (4,)*4 for i,w in enumerate(edges) if i != 3)
                    assert all(w == () for i,w in enumerate(corners) if i not in (3,4))
                    assert corners[3] == (corners[4][0], *corners[4][:0:-1])
                    seen.add((edges[3], corners[3]))
                assert seen == expected
            rows.append(record)
        return {'seed': FACE, 'excluded_face_words': sorted(RETIRED),
                'maximum_shoulder_label_tested': MAX_LABEL, 'acute_joins': joins,
                'angular_belts_by_degree_pattern': {'all_trivalent': 1, 'mixed_3_4': 1,
                                                    'all_quadrivalent': 0},
                'belts': rows}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
