"""Common folds and exposed-rim compatibility for the octagon's (4,4) belt.

Run with python3.10 research/parquet_octagon_all_quad_44.py.
T and Z name the triangle and the (3,3,6,6) trapezoid on a marked edge.
The two panels over 12--12 seed edges distinguish the three candidates.
"""

import json

from flint import arb, ctx

from parquet_hp_outer import neighbors
from parquet_layer_lengths import layer_lengths
from parquet_octagon_44_rim import gaps_at, rim_certificate
from parquet_octagon_44_roots import certified_roots, root_ball
from parquet_octagon_all_quad import FACE
from parquet_octagon_remaining_screen import PANELS, screened_assignments
from parquet_trivalent_ring import trig_ball


def panel_pair(panels, corners):
    """Check the shared structure that the local-link and rim proofs use."""
    triangle, trapezoid = PANELS
    rectangle = (4,) * 4
    assert corners == tuple(rectangle if n == 6 else triangle for n in FACE)
    pair = []
    for a, b, panel in zip(FACE, FACE[1:] + FACE[:1], panels):
        if a != b:
            assert panel == triangle
        elif a == 6:
            assert panel == trapezoid
        else:
            assert panel in PANELS
            pair.append('T' if panel == triangle else 'Z')
    return ''.join(sorted(pair))


def census():
    case = (4, 4)
    count, assignments = screened_assignments(cases=(case,))[case]
    roots = certified_roots()
    assert set(roots) == {9, 10, 11}
    cover = rim_certificate()

    with ctx.workprec(192):
        values = {}
        for n, record in roots.items():
            x = root_ball(record.bracket)
            required = trig_ball(n)[0]
            # At the mixed tip, label n forces the same label on the other
            # end of the exposed edge of the triangle at a seed 12.
            assert neighbors(n) == {n}
            triangle_gap, trapezoid_gap = gaps_at(x)
            assert all(not required.overlaps(g) for g in (triangle_gap, trapezoid_gap))
            degrees = 180 / arb.pi()
            values[n] = {
                'x_approx': round(float(x), 14),
                'x_bracket': [str(q) for q in record.bracket],
                'required_sector_degrees': f'180 - 360/{n}',
                'opposite_end_gap_degrees_approx': {
                    'T': round(float(triangle_gap.acos() * degrees), 6),
                    'Z': round(float(trapezoid_gap.acos() * degrees), 6),
                },
            }

    rows = []
    for panels, corners in assignments:
        pair = panel_pair(panels, corners)
        positive = layer_lengths(FACE, panels, corners)
        assert positive
        labels = [n for n, record in sorted(roots.items())
                  if 'Z' not in pair or record.allows_12_trapezoid]
        rows.append({
            'panels_on_12_12_edges': pair,
            'edge_words': panels, 'corner_words': corners,
            'positive_shared_lengths': positive,
            'outer_link_root_labels': labels, 'rim_compatible_root_labels': [],
        })
    rows.sort(key=lambda row: row['panels_on_12_12_edges'])
    assert [row['panels_on_12_12_edges'] for row in rows] == ['TT', 'TZ', 'ZZ']
    return {
        'seed': FACE, 'belt': case,
        'scope': 'Face words after retirement of the previously classified types.',
        'parameter': 'Cosine of the interior dihedral on each 6--12 seed edge.',
        'panel_words': dict(zip('TZ', PANELS)),
        'screened_indexed_assignments': count, 'screened_orbits': len(rows),
        'roots_by_forced_label_at_mixed_tip': values, 'assignments': rows,
        'locally_feasible_assignment_root_pairs': sum(len(r['outer_link_root_labels']) for r in rows),
        'rim_survivors_up_to_symmetry': 0,
        'whole_domain_rim_check': cover,
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
