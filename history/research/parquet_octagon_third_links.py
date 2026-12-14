"""Outer-vertex census for the third trivalent belt of (6,6,12,12)^2.

Run with Python 3.10 and python-flint. Panel words start with the two
seed-edge endpoints. All length-admissible assignments have a forced
trivalent triangle tip, whose spoke must carry one dihedral at both ends.
"""

import json

from parquet_mixed_chains import REAL, tri_cos
from parquet_side_lengths import screen_lengths
from parquet_trivalent_panel_screen import flip_panel, screen
from parquet_trivalent_ring import ANGLE, DEN
from parquet_trivalent_survey import move_pattern, relabel


FACE = (6, 6, 12, 12)*2
BELT = ((12, 3), (3, 12), (6, 3), (3, 6))*2


def move_panels(panels, k, d):
    if d == 1:
        return relabel(panels, k, d)
    return tuple(flip_panel(panels[(k-i-1) % len(panels)]) for i in range(len(panels)))


def census():
    assignments = set(screen(FACE, BELT)['surviving_assignments'])
    symmetries = [(k, d) for d in (1, -1) for k in range(len(FACE))
                  if relabel(FACE, k, d) == FACE and move_pattern(BELT, k, d) == BELT]
    representatives = {min(move_panels(p, k, d) for k, d in symmetries) for p in assignments}
    fixed_counts = []
    for k, d in symmetries:
        assert {move_panels(p, k, d) for p in assignments} == assignments
        fixed_counts.append(sum(move_panels(p, k, d) == p for p in assignments))
    assert len(assignments) == 100 and sum(fixed_counts) == len(symmetries)*len(representatives)
    assert len(representatives) == 34
    assert all(screen_lengths(FACE, p)['positive_lengths_exist'] for p in representatives)

    forced = []
    for i in (2, 6):
        j = (i+1) % len(FACE)
        assert FACE[i] == FACE[j] == 12
        tips = {(p[i], p[i-1][2], p[j][-1]) for p in assignments}
        assert tips == {((3, 3, 3), 6, 6)}
        left, right = BELT[i]
        assert (left, right) == (6, 3) and BELT[j] == (3, 6)
        # All three known sectors meet at one triangle apex. Even the
        # smallest fourth angle would give zero defect.
        assert 2*ANGLE[6] + ANGLE[3] + ANGLE[3] == 2*DEN
        seed_fold = tri_cos(left, right, FACE[i], True)
        tip_fold = tri_cos(6, 3, 6, True)
        assert seed_fold == (1-2*REAL(3).sqrt())/3
        assert tip_fold == -REAL(1)/3 and seed_fold != tip_fold
        forced.append(i)
    return {'face': FACE, 'belt': BELT, 'indexed_assignments': len(assignments),
            'fixed_counts': fixed_counts, 'symmetries_offset_direction': symmetries,
            'positive_length_classes': len(representatives), 'obstructed_triangle_edges': forced,
            'tip_sector_labels': [6, 3, 6], 'spoke_cosine_at_seed': '(1-2*sqrt(3))/3',
            'spoke_cosine_required_at_tip': '-1/3', 'outer_link_survivors_up_to_symmetry': 0}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
