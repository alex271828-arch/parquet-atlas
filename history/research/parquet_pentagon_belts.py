"""Census of belts and closed types over P after the eleven earlier exclusions.

Run with python3.10 research/parquet_pentagon_belts.py.
"""
from collections import Counter
from itertools import product
import json

from flint import ctx

from parquet_belt_analysis import analyze_document
from parquet_face_domains import canonical_face, get_catalogue
from parquet_hp_window import boundary_transfer, quad_domain
from parquet_layer_belts import layer_spokes
from parquet_layer_links import angle
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_pentagon_bounds import (
    FACE, RETIRED, certify as local_bounds, corner_states, incoming_folds, overlap,
)
from parquet_pentagon_five_apex import degree_five_apex
from parquet_pentagon_five_floor import check_five_floor
from parquet_pentagon_witnesses import witnesses
from parquet_right_octagon_closures import check_prism_cap
from parquet_trivalent_survey import move_pattern


UPRIGHT = ((4, 4),) * 5
TILTED = ((4, 4), (4, 4), (12, 4), (4, 12), (4, 4))
TWO_QUADS = ((4, 4), (4, 4), (4, 3, 3), (3, 3, 4), (4, 4))


def pairwise_candidates(*, require_degree_five=False, match_folds=True):
    """Enumerate residual rings, partitioned by whether the seed has degree five."""
    catalogue = get_catalogue(RETIRED)
    domains = {f: [s for s in corner_states(f) if require_degree_five or len(s) <= 3]
               for f in set(FACE)}
    edges = []
    for i, label in enumerate(FACE):
        other = FACE[(i + 1) % len(FACE)]
        edges.append({
            s: [t for t in domains[other] if catalogue.admits_edge(s[-1], t[0])
                and (not match_folds or overlap(incoming_folds(label, s[::-1]), incoming_folds(other, t)))]
            for s in domains[label]
        })

    def extend(path):
        choices = edges[len(path) - 1][path[-1]]
        if len(path) == len(FACE):
            if require_degree_five and all(len(star) < 4 for star in path):
                return
            if path[0] in choices and path <= move_pattern(path, 0, -1):
                yield path
            return
        for state in choices:
            yield from extend(path + (state,))

    for start in domains[FACE[0]]:
        yield from extend((start,))


def five_valent_belts(raw_count):
    def locations(rings):
        return Counter((len(ring[0]) == 4, sum(len(ring[i]) == 4 for i in (2, 3))) for ring in rings)

    before = locations(pairwise_candidates(require_degree_five=True, match_folds=False))
    candidates = list(pairwise_candidates(require_degree_five=True))
    after = locations(candidates)
    assert sum(before.values()) == raw_count
    assert len(candidates) == 771
    apex = degree_five_apex()
    floor = check_five_floor(candidates)
    rows = [{'degree_five_apex': a, 'degree_five_floor_corners': f,
             'before_folds': before[a, f], 'after_individual_edge_tests': after[a, f]}
            for a, f in sorted(before)]
    return {'counts_by_location_up_to_reflection': rows,
            'before_folds': raw_count, 'after_individual_edge_tests': len(candidates),
            'apex_obstruction': apex, 'floor_obstruction_for_remaining_rings': floor,
            'compatible_belts_up_to_reflection': apex['degree_five_apex_belts'] + floor['rings_after_roof_test']}


def anchored_belts():
    pairwise = Counter()
    survivors = []
    all_quad = []
    for belt in pairwise_candidates():
        quads = sum(len(state) == 3 for state in belt)
        pairwise[quads] += 1
        if quads == len(FACE):
            all_quad.append(belt)
            continue
        try:
            layer_spokes(FACE, belt, exact=False)
            layer_spokes(FACE, belt, exact=True)
        except ValueError:
            continue
        survivors.append(belt)
    assert set(survivors) == {UPRIGHT, TILTED, TWO_QUADS}
    return dict(sorted(pairwise.items())), survivors, all_quad


def check_all_quadrivalent(candidates):
    """Propagate the left eave's allowed cosines through the apex to the right eave."""
    apex_counts = Counter(belt[0] for belt in candidates)
    assert apex_counts == {(3, m, 3): 14 for m in (3, 4, 5)}
    eave = (3, 3, 3)
    assert all(belt[-1] == belt[1] == eave for belt in candidates)
    # The eaves have the same open interval in either direction.
    low, high = quad_domain(12, eave)
    assert high == 2 / REAL(3).sqrt() - 1 and low == -high
    for apex in apex_counts:
        # Each apex transfer is decreasing, so its supremum comes from the
        # lower endpoint of the common input domain. Even this limiting
        # outgoing cosine is below the infimum allowed by the other eave.
        apex_low, apex_high = quad_domain(3, apex)
        left = apex_low if REAL.gt(apex_low, low) else low
        right = apex_high if REAL.lt(apex_high, high) else high
        assert REAL.lt(left, right)
        assert REAL.lt(boundary_transfer(3, apex, left), low)
    return {'candidates_up_to_reflection': len(candidates),
            'candidates_by_middle_apex_label': {s[1]: n for s, n in sorted(apex_counts.items())},
            'compatible_folds_up_to_reflection': 0}


def check_tilted_upper_face():
    catalogue = get_catalogue(RETIRED)
    prefix = (12, 3, 12)
    readings = [w for w in catalogue.edge_words(12, 3) if w[:3] == prefix and len(w) >= 5]
    assert {w for w in readings if w[-1] != 12 and w[3] != 12} == {(12, 3, 12, 4, 4)}
    assert all(w[-1] == w[3] for w in readings)
    folds = {}
    for f in (3, 12):
        folds[f] = [tri_cos(f, a, b, True) for a, b in product((3, 4, 5), repeat=2)
                    if abs(angle(a)-angle(b)) < angle(f) < angle(a)+angle(b) < 1]
    assert all(a != b for a, b in product(folds[3], folds[12]))
    assert trig(3, True)[1]/2 != trig(3, True)[0]


def census():
    with ctx.workprec(192):
        bounds = local_bounds()
        raw = bounds['by_maximum_allowed_degree']
        five = five_valent_belts(raw[5]['up_to_reflection'] - raw[4]['up_to_reflection'])
        pairwise, anchored, all_quad = anchored_belts()
        all_quad_folds = check_all_quadrivalent(all_quad)
        examples = witnesses()
        example_counts = Counter((ex['belt'], ex['marked_edge_words'], ex['marked_corner_words'])
                                 for ex in examples)
        rows = []
        for belt in sorted(anchored):
            layer = analyze_document({'seed': FACE, 'corner_states': belt, 'excluded_face_words': RETIRED})
            survivors = layer['survivors']
            for row in survivors:
                words = row['edge_words']
                if belt != TILTED:
                    assert all(words[i] == (4,)*4 for i in (0, 1, 3, 4))
                row['unmarked_closures'] = example_counts[belt, words, row['corner_words']]
            # Exhaustiveness of the witnessed counts is proved in the companion paper.
            closed = sum(row['unmarked_closures'] for row in survivors)
            assert closed == {UPRIGHT: 1, TILTED: 6, TWO_QUADS: 4}[belt]
            if belt == TILTED:
                # In the two flank panels, a P roof uses the full side of
                # its equilateral triangle; the K roof uses strictly less.
                # The middle panel requires those spokes to have equal length.
                for row in survivors:
                    words = row['edge_words']
                    row['equal_flank_types'] = canonical_face(words[1]) == canonical_face(words[3])
                assert sum(row['equal_flank_types'] for row in survivors) == 4
            rows.append({'corner_states': belt, 'raw_panel_assignments': layer['raw_after_exclusions'],
                         'after_outer_links': layer['after_outer_links'],
                         'after_positive_lengths': layer['after_positive_lengths'],
                         'first_layers': survivors, 'unmarked_closures': closed})
        # An all-rectangle rim of P includes a 4--12 edge, the very local
        # obstruction to any further layer used for the right octagon.
        check_prism_cap()
        check_tilted_upper_face()
    return {**bounds, 'excluded_face_words': sorted(RETIRED),
            'degree_five_belts': five, 'distinct_unmarked_closed_types': len(examples),
            'pairwise_fold_candidates_by_quadrivalent_corner_count': pairwise,
            'anchored_belts': rows,
            'all_quadrivalent_candidates_before_simultaneous_folds': all_quad,
            'all_quadrivalent_simultaneous_folds': all_quad_folds,
            'closed_types_with_maximum_seed_degree_at_most_four': len(examples),
            'closed_type_lower_bound': len(examples), 'verified_closed_examples': examples}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
