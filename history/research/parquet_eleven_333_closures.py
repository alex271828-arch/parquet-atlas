"""All closed types over the (3,3,3) belt on (6,12^10). Run with Python 3.10 and python-flint."""

import json
from collections import Counter

from parquet_eleven_333_hex_metrics import certify as upper_models
from parquet_eleven_333_layer import census as one_layer
from parquet_eleven_333_upper_links import certify as upper_links
from parquet_trivalent_ring import ANGLE, DEN


def census():
    first = one_layer()
    links = upper_links()
    models = upper_models()
    rows = []
    for row in first['layers']:
        if not row['passes_base_shortening']:
            continue
        assert row['parquet_realization_verified']
        rim = row['canonical_rim_word']
        # The eleven-gon and twelve lateral faces are joined to one rim face.
        vertices = 11 + len(rim)
        rows.append({'first_layer': row['pattern'], 'extra_band': False,
                     'terminal_face_word': rim, 'vertices': vertices,
                     'edges': vertices + 12, 'faces': 14})

    # At a noncollapsed vertex of the second rim a further pair would have
    # to span strictly more than 120 degrees with sum strictly below 150.
    pair_sums = [ANGLE[a]+ANGLE[b] for a in (3, 4, 5) for b in (3, 4, 5)]
    assert not any(ANGLE[6] < s < 2*DEN - ANGLE[6] - ANGLE[4] for s in pair_sums)
    # At a collapsed vertex two minimal additional sectors already give zero defect.
    assert 2*ANGLE[4] + 3*ANGLE[3] == 2*DEN
    for model in models:
        # The reflection fixing the unique exceptional basal corner fixes its
        # rim edge 5 and the opposite rim edge 2, and preserves both parities.
        for key in ('shrinking_rim_edges', 'triangular_rim_edges'):
            assert sorted((4-j) % 6 for j in model[key]) == model[key]
        rows.append({'first_layer': 'TTTTTT', 'extra_band': True, **model})
    counts = dict(Counter(row['first_layer'] for row in rows))
    assert counts == {'TTTTTT': 5, 'TZTTZT': 1, 'ZZZZZZ': 1}
    return {'marked_face': first['marked_face'], 'links': links,
            'closures_by_first_layer': counts, 'closed_polyhedron_types': len(rows),
            'rim_edge_indexing': '5 lies above the exceptional base corner; 2 is opposite.',
            'types': rows}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
