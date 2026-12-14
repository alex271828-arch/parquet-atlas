"""Closed unmarked types through the (3,3,3) belt of N=(6,12,12)^3.

Run with python3.10 research/parquet_nonagon_333_closures.py.
The six letters index the even directions in steps of 30 degrees.
"""
import json
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path

from flint import ctx

from parquet_decagon_333_closures import first_slab, verified_code
from parquet_eleven_333_layer import canonical_face
from parquet_mixed_chains import trig
from parquet_nonagon_333_ends import add_hex_band, certify as upper_bands
from parquet_nonagon_333_layers import FACE, RETIRED, layer_census
from parquet_nonagon_333_witnesses import GROWING_BASE, verify as planar_witnesses
from parquet_unequal_decagon_layers import parse_include_retired


OUTPUT = Path(__file__).resolve().parents[1] / 'output'


def previous_maps():
    """Find earlier slab maps containing the same unmarked nonagonal facet."""
    previous = {}
    for name in ('octagon-closures', 'decagon-333-closures', 'unequal-decagon-closures'):
        source = 'parquet-' + name + '.json'
        for row in json.loads((OUTPUT / source).read_text())['types']:
            if any(canonical_face(tuple(f['angle_labels'])) == FACE for f in row['faces']):
                previous[row['unmarked_map_sha256']] = (source, row['pattern'])
    return previous


def census(*, include_retired=False):
    excluded = set() if include_retired else RETIRED
    first = layer_census(retired=RETIRED, include_retired=include_retired)
    ends = upper_bands()
    layers = {row['pattern']: row for row in first['layers']}
    witnesses = planar_witnesses(layers)
    previous = previous_maps() if include_retired else {}
    codes, overlaps, models = set(), set(), []
    with ctx.workprec(192):
        angles = {120//n: (-trig(n, True)[0], trig(n, True)[1]) for n in (3, 4, 6, 12)}
        for witness in witnesses:
            pattern = witness['pattern']
            points, faces = first_slab(witness, FACE)
            rim, rim_word = faces[-1]
            assert canonical_face(rim_word) == layers[pattern]['rim_word']
            cases = []
            if layers[pattern]['rim_word'] not in excluded:
                cases.append(('immediate', None, points, faces))
            if pattern == ends['word_with_upper_band'] and (4,)*4 not in excluded:
                assert rim_word == (6,)*6
                for parity, collapsed in product((0, 1), (False, True)):
                    if ends['terminal_words'][collapsed] in excluded:
                        continue
                    lifted, upper = add_hex_band(points, rim, GROWING_BASE, parity, collapsed)
                    kind = 'upper_band_three_triangles' if collapsed else 'upper_band_three_trapezoids'
                    cases.append((kind, parity, lifted, faces[:-1] + upper))
            for kind, parity, vertices, facets in cases:
                code = verified_code(vertices, facets, angles)
                assert code not in codes
                codes.add(code)
                fingerprint = sha256(repr(code).encode()).hexdigest()
                retired = {canonical_face(word) for _, word in facets} & RETIRED
                row = {
                    'pattern': pattern, 'closure': kind, 'shrinking_parity': parity,
                    'first_rim_word': canonical_face(rim_word),
                    'terminal_face_word': canonical_face(facets[-1][1]),
                    'vertices': len(vertices), 'edges': sum(len(r) for r, _ in facets)//2,
                    'facet_count': len(facets), 'unmarked_map_sha256': fingerprint,
                    'excluded_face_words_present': sorted(retired),
                    'faces': [{'vertices': r, 'angle_labels': w} for r, w in facets],
                }
                assert not retired or include_retired
                if retired:
                    assert len(retired) == 1 and fingerprint in previous
                    row['previous_census'], row['previous_pattern'] = previous[fingerprint]
                    overlaps.add(fingerprint)
                models.append(row)
    assert overlaps == previous.keys()
    new = [r for r in models if not r['excluded_face_words_present']]
    return {
        'seed': FACE, 'belt_at_the_three_120_degree_corners': (3, 3, 3),
        'excluded_face_words': sorted(RETIRED),
        'first_layer_census': first, 'upper_band_census': ends, 'planar_witnesses': witnesses,
        'types_by_first_layer': dict(Counter(r['pattern'] for r in models)),
        'new_types_by_first_layer': dict(Counter(r['pattern'] for r in new)),
        'distinct_unmarked_closed_types': len(models), 'new_unmarked_closed_types': len(new),
        'types': models,
    }


if __name__ == '__main__':
    print(json.dumps(census(include_retired=parse_include_retired()), indent=2))
