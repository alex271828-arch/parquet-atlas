"""Classify closed parquet polyhedra with a right heptagon after the K pass."""
import json

from flint import ctx

from parquet_face_domains import canonical_face
from parquet_right_heptagon_belts import FACE, RETIRED, candidates, census as ordinary_census
from parquet_right_heptagon_fives import certify as degree_five_check
from parquet_right_heptagon_geometry import prism


def census():
    with ctx.workprec(192):
        ordinary = ordinary_census()
        fives = degree_five_check()
        witness = prism()
        preliminary = dict(ordinary['edgewise_degree_three_four'])
        preliminary['contains_degree_five'] = sum(
            any(len(s) == 4 for s in belt) for belt in candidates(include_fives=True)
        )
    assert ordinary['seed'] == fives['seed'] == witness['base_word'] == FACE
    assert preliminary == {'all_trivalent': 1, 'mixed': 660,
                           'all_quadrivalent': 18, 'contains_degree_five': 522}
    assert ordinary['compatible_all_quadrivalent'] == fives['angular_belts_with_degree_five'] == 0
    row, = ordinary['belts']
    assert row['corner_states'] == ((4,4),) * 7
    assert row['survivors'] == [{'edge_words': ((4,)*4,)*7, 'corner_words': ((),)*7}]
    words = [canonical_face(tuple(f['angle_labels'])) for f in witness['faces']]
    assert words.count(canonical_face(FACE)) == 2 and words.count((4,)*4) == 7
    assert not RETIRED.intersection(words)
    return {'seed': FACE, 'excluded_nonconstant_words': sorted(RETIRED),
            'all_constant_words_allowed': True, 'edgewise_belts_up_to_reflection': preliminary,
            'degree_three_four_after_central_folds': ordinary['after_center_folds'],
            'angular_belts_up_to_reflection': 1, 'sole_angular_belt': row['corner_states'],
            'degree_five_local_obstruction': fives, 'first_layer_types': 1,
            'closed_unmarked_types': 1, 'types': [witness]}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
