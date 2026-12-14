"""Enumerate the first layers and test the exposed rim of the (3,4) belt.

Run with python3.10 research/parquet_octagon_all_quad_34.py.
Number seed vertices from 0 in the order (6,6,12,12,6,6,12,12). Edge i
starts at vertex i. The corner-only faces at vertices 4 and 5 are rectangles.
"""

import json
from itertools import combinations_with_replacement, product

from flint import ctx

from parquet_layer_lengths import layer_lengths
from parquet_octagon_34_local import local_root_labels
from parquet_octagon_44_rim import rim_certificate
from parquet_octagon_44_roots import certified_roots, root_ball
from parquet_octagon_all_quad import FACE
from parquet_octagon_remaining_screen import PANELS, screened_assignments


def census():
    case = (3, 4)
    indexed, assignments = screened_assignments(cases=(case,))[case]
    roots = certified_roots()
    rim = rim_certificate()
    rows = []
    for i, assignment in enumerate(assignments, 1):
        panels, corners = assignment
        # This also checks that each assignment has the mixed triangle and
        # neighbouring 12--12 tip required by the whole-domain rim proof.
        labels = local_root_labels(assignment, roots)
        word = ''.join('TZ'[PANELS.index(panel)] for panel in panels)
        arms = sorted((word[1] + word[2], word[7] + word[6]))
        positive = layer_lengths(FACE, panels, corners)

        # Independent length check. All spokes except those on edge 4 have
        # a common length r. For edges 1,2,7,6 let d_i = base_i - r.
        # This is zero for T and strictly positive for Z. Vertical seed
        # closure requires sqrt(3)/2*d_1 + d_2 = sqrt(3)/2*d_7 + d_6.
        # Horizontal closure sets base_4 = base_0 + (d_1 + d_7)/2 > 0.
        assert positive == (arms.count('TT') != 1)
        rows.append({
            'id': i, 'panels_in_seed_order': word, 'arms': arms,
            'local_root_labels': labels, 'positive_shared_lengths': positive,
            'root_labels_after_lengths': labels if positive else (),
            'rim_compatible_root_labels': (),
        })

    arm_types = ('TT', 'TZ', 'ZT', 'ZZ')
    keys = {(r['panels_in_seed_order'][0], tuple(r['arms'])) for r in rows}
    assert keys == set(product('TZ', combinations_with_replacement(arm_types, 2)))
    assert len(keys) == len(rows)
    assert rim['rim_survivors_up_to_symmetry'] == 0
    with ctx.workprec(192):
        counts = {
            n: {
                'x_approx': round(float(root_ball(record.bracket)), 14),
                'x_bracket': [str(q) for q in record.bracket],
                'after_outer_links': sum(n in r['local_root_labels'] for r in rows),
                'after_shared_lengths': sum(n in r['root_labels_after_lengths'] for r in rows),
                'after_rim': sum(n in r['rim_compatible_root_labels'] for r in rows),
            }
            for n, record in sorted(roots.items())
        }
    return {
        'seed': FACE, 'belt': case,
        'scope': 'Face words after retirement of the previously classified types.',
        'parameter': 'Cosine of the interior dihedral on every 6--12 seed edge.',
        'panel_words': dict(zip('TZ', PANELS)),
        'corner_words_in_seed_order': assignments[0][1],
        'arm_order': 'From a 6 with a triangular corner face, take the mixed edge and then the 12--12 edge.',
        'screened_indexed_assignments': indexed, 'screened_orbits': len(rows),
        'orbits_after_shared_lengths': sum(bool(r['root_labels_after_lengths']) for r in rows),
        'counts_by_forced_label_at_rectangle_side_mixed_tip': counts,
        'assignments': rows,
        'rim_survivors_up_to_symmetry': rim['rim_survivors_up_to_symmetry'],
        'whole_domain_rim_check': rim,
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
