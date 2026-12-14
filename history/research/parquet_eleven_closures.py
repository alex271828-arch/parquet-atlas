"""Closed types containing (6,12^10), including the (5,5) length and link tests."""

import json

from parquet_eleven_333_closures import census as quadrivalent_closures
from parquet_eleven_55_lengths import certify as supported_patch
from parquet_eleven_55_links import certify as pentagon_apex
from parquet_eleven_belts import FACE, certify as belts
from parquet_eleven_layers import census as other_quadrivalent_layers
from parquet_mixed_chains import REAL, tri_cos
from parquet_side_lengths import closure_matrix, screen_lengths, trivalent_patch
from parquet_trivalent_panel_screen import screen


def census():
    trivalent = {}
    for row in belts()['belts']:
        belt = row['corner_states']
        if len(belt[0]) == 2:
            panels, = screen(FACE, belt)['surviving_assignments']
            trivalent[belt[0]] = panels
    panels = trivalent[5, 5]
    assert panels == tuple((5,)*5 if i % 2 == 0 else (4,)*4 for i in range(len(FACE)))
    intrinsic = screen_lengths(FACE, panels)
    assert intrinsic['positive_lengths_exist']
    patch = supported_patch()
    # Check that the independently supported spatial witness solves the same equations.
    metric = {}
    upper = patch['pentagon_upper_lengths_in_left_right_pairs']
    assert len(upper) == 12
    for i, (width, spoke) in enumerate(zip(patch['basal_widths'], patch['spoke_lengths'])):
        metric[f'base_{i}'] = width
        metric[f'spoke_{i}'] = spoke
        if i % 2:
            metric[f'rim_{i}_0'] = width
        else:
            left, right = upper[i:i+2]
            metric[f'rim_{i}_0'], metric[f'rim_{i}_1'] = right, left
    names, rows = closure_matrix(trivalent_patch(FACE, panels))
    assert set(names) == set(metric)
    assert all(sum(a*metric[k] for a, k in zip(row, names)) == 0 for row in rows)
    apex = pentagon_apex()
    assert apex['strictly_convex_completions_of_pentagon_apex'] == 0

    seven = quadrivalent_closures()
    # All (4,4) panels are rectangles. Their common vertical height makes
    # the new rim a translate of the seed, with two 90-degree sectors below
    # each vertex. The same mixed 12--6 transition obstruction forces a cap.
    assert trivalent[4, 4] == ((4,)*4,)*len(FACE)
    assert all(tri_cos(f, 4, 4, True) == REAL(0) for f in FACE)
    assert seven['links']['compatible_upper_transitions_on_a_12_6_edge'] == 0
    counts = {'(4,4)': 1, '(5,5)': 0, '(3,3,3)': seven['closed_polyhedron_types']}
    for m in (4, 5):
        layer = other_quadrivalent_layers(m)
        assert layer['extendible_one_layer_types_up_to_reflection'] == 0
        counts[f'(3,{m},3)'] = 0
    # The prism has two eleven-gonal facets. Each previously certified
    # (3,3,3) type has exactly one, so there is no cross-belt duplication.
    return {'face': FACE, 'five_five': {'intrinsic': intrinsic, 'supported_patch': patch,
                                        'outer_vertex': apex},
            'types_by_belt': counts, 'unmarked_closed_types': sum(counts.values())}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
