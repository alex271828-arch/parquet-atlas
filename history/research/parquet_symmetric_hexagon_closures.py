"""Exhaust the post-G parquet polyhedra containing S=(3,12,12,3,12,12)."""
import json

from flint import ctx

from parquet_face_domains import canonical_face
from parquet_symmetric_hexagon_belts import FACE, RECTANGLE, RETIRED, census as ordinary_census
from parquet_symmetric_hexagon_fives import certify as degree_five_certificate
from parquet_symmetric_hexagon_geometry import prism


def census():
    with ctx.workprec(192):
        ordinary = ordinary_census()
        fives = degree_five_certificate()
        witness = prism()
    assert ordinary['seed'] == fives['seed'] == witness['base_word'] == FACE
    assert fives['degree_five_first_rim_survivors'] == 0
    surviving_belt, = (row for row in ordinary['belts'] if row['survivors'])
    assert surviving_belt['corner_states'] == ((4, 4),) * 6
    layer, = surviving_belt['survivors']
    assert layer['edge_words'] == (RECTANGLE,) * 6 and layer['corner_words'] == ((),) * 6
    words = [canonical_face(tuple(f['angle_labels'])) for f in witness['faces']]
    assert words.count(canonical_face(FACE)) == 2 and words.count(RECTANGLE) == 6
    assert not RETIRED.intersection(words)
    return {
        'seed': FACE,
        'excluded_nonconstant_words': sorted(RETIRED),
        'all_constant_words_allowed': True,
        'ordinary_belts_by_degree_pattern': ordinary['angular_belts_by_degree_pattern'],
        'ordinary_first_layer_assignments_before_outer_links': sum(
            r['raw_after_exclusions']['up_to_symmetry'] for r in ordinary['belts']),
        'ordinary_first_layers_after_outer_links': ordinary['after_outer_links_up_to_symmetry'],
        'degree_five_test': fives,
        'sole_angular_belt_admitting_a_first_layer': surviving_belt['corner_states'],
        'closed_unmarked_types': 1,
        'types': [witness],
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
