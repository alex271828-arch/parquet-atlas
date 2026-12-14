"""Census of common folds, positive lengths and compatible rims on the (3,3) belt.

Run with python3.10 research/parquet_octagon_all_quad_33.py. Candidate IDs
are one-based in the canonical order returned by screened_assignments.
"""
import json
from fractions import Fraction

from parquet_octagon_33_lengths import shared_lengths
from parquet_octagon_33_local import certify_local
from parquet_octagon_33_rim import rim_certificate
from parquet_octagon_all_quad import FACE
from parquet_octagon_remaining_screen import screened_assignments


def census():
    case = (3, 3)
    indexed, assignments = screened_assignments(cases=(case,))[case]
    local = certify_local(assignments)
    lengths = {i for i, assignment in enumerate(assignments, 1) if shared_lengths(*assignment)}
    joint = lengths.intersection(local['common_x_ids'])
    flexible = joint.intersection(local['flexible_ids'])
    isolated = set()
    root_rows = []
    for key, record in local['roots'].items():
        ids = joint.intersection(record['isolated_ids'])
        assert not ids & (isolated | flexible)
        isolated.update(ids)
        left, right = map(Fraction, record['bracket'])
        root_rows.append({
            'root': key, 'x_approx': float((left + right)/2),
            'x_bracket': record['bracket'],
            'orbits_requiring_this_root_before_lengths': len(record['isolated_ids']),
            'orbits_requiring_this_root_with_lengths': len(ids),
            'ids_requiring_this_root_with_lengths': sorted(ids),
        })
    assert joint == flexible | isolated
    # This independent necessary edge test covers every screened candidate,
    # including those that can already be excluded using the common folds.
    rim = rim_certificate(assignments)
    return {
        'seed': FACE, 'belt': case,
        'scope': 'Remaining face words after retirement of the previously classified types.',
        'parameter': 'Cosine of the interior dihedral on each 6--12 seed edge.',
        'numbering': 'One-based sorted canonical (edge words, corner words) assignments from screened_assignments.',
        'screened_indexed_assignments': indexed, 'screened_orbits': len(assignments),
        'common_x_orbits': len(local['common_x_ids']), 'positive_lengths_alone_orbits': len(lengths),
        'common_x_and_positive_lengths_orbits': len(joint),
        'common_witness_interval_for_flexible_orbits': local['common_open_interval'],
        'with_an_interval_of_folds_before_lengths': len(local['flexible_ids']),
        'with_an_interval_of_folds_and_positive_lengths': len(flexible),
        'with_an_isolated_fold_and_positive_lengths': len(isolated),
        'ids_with_an_interval_and_positive_lengths': sorted(flexible),
        'isolated_folds': root_rows,
        'rim_survivors_up_to_symmetry': rim['rim_survivors_up_to_symmetry'],
        'whole_domain_rim_check': rim,
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
