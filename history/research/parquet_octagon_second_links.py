"""Outer-vertex census for the second trivalent belt of (6,6,12,12)^2."""

import json
from collections import defaultdict

from parquet_eleven_55_links import certify as check_pentagon_links
from parquet_side_lengths import screen_lengths
from parquet_trivalent_panel_screen import screen


FACE = (6, 6, 12, 12)*2
BELT = ((5, 5), (5, 5), (5, 4), (4, 5))*2


def census():
    panel_screen = screen(FACE, BELT)
    panels, = panel_screen['surviving_assignments']
    assert panel_screen['after_spoke_test']['oriented'] == 1
    assert panels == ((5,)*5, (5,)*5, (4,)*4, (5,)*5)*2
    lengths = screen_lengths(FACE, panels)
    assert lengths['positive_lengths_exist']

    endpoints = defaultdict(list)
    for i, word in enumerate(panels):
        j = (i+1) % len(FACE)
        # At each seed corner the two prescribed panels are equiangular.
        # Their angles at the far end of their common spoke therefore
        # agree with their basal angles, so the upper gap is the seed angle.
        adjacent = (panels[i-1][0], word[0])
        assert adjacent == BELT[i]
        assert sorted(adjacent) == ([5,5] if FACE[i] == 6 else [4,5])
        if word[0] == 5:
            endpoints[FACE[i], FACE[j]].append(i)
    assert sum(map(len, endpoints.values())) == 6
    links = check_pentagon_links(tuple(endpoints))
    assert links['strictly_convex_completions_of_pentagon_apex'] == 0
    return {
        'face': FACE, 'belt': BELT, 'raw_indexed_assignments': panel_screen['raw']['oriented'],
        'positive_length_assignments_up_to_symmetry': 1, 'length_test': lengths,
        'pentagons_by_spoke_endpoint_labels': [
            {'endpoint_labels': pair, 'seed_edge_indices': edges} for pair, edges in endpoints.items()
        ],
        'apex_sectors_in_cyclic_order': [5, 3, 3, 3, 3],
        'apex_link_angle': links['link_angle_at_w_in_degrees'],
        'outer_link_survivors_up_to_symmetry': 0,
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
