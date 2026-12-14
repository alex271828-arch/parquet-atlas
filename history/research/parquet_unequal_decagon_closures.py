"""Closed types over E=(6,12^2,6,12^6), with and without earlier face exclusions.

Run with python3.10 research/parquet_unequal_decagon_closures.py.
T/Z are read on directions 0,2,...,10. The growing directions absent
from the seed are 1 and 5. A polyhedron type is its unmarked facet
incidences with cyclic angle labels, allowing reflection.
"""
import json
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path

from flint import ctx

from parquet_belt_analysis import analyze_document
from parquet_decagon_333_closures import first_slab, verified_code
from parquet_decagon_belts import certify as belt_joins
from parquet_eleven_333_layer import canonical_face
from parquet_eleven_55_links import certify as pentagon_apex
from parquet_hp_outer import neighbors
from parquet_layer_links import outer_link
from parquet_mixed_chains import tri_cos, trig
from parquet_unequal_decagon_ends import add_hex_band, certify as upper_bands
from parquet_unequal_decagon_layers import FACE, RETIRED, layer_census, parse_include_retired
from parquet_unequal_decagon_witnesses import GROWING_BASE, verify as planar_witnesses


OUTPUT = Path(__file__).resolve().parents[1] / 'output'


def other_belts(excluded=RETIRED):
    # Both runs have even length: a trivalent run alternates reversals;
    # the transfer on a quadrivalent run is an involution. Two, four and
    # six steps thus expose the same sector and fold at both ends, so
    # the complete two-run join menu for the symmetric decagon applies.
    summaries = {}
    for arm, star, other_arm in belt_joins()['admissible_arm_joins']:
        assert other_arm == arm
        if star == (3, 3, 3):
            continue
        run = (arm, arm[::-1])
        belt = (star,) + run + (star,) + run * 3
        report = analyze_document({'seed': FACE, 'corner_states': belt, 'excluded_face_words': excluded})
        layers = report['survivors']
        if star == (4, 4):
            assert len(layers) == 1 and layers[0]['edge_words'] == ((4,)*4,) * 10
            assert all(tri_cos(f, 4, 4, True) == 0 for f in FACE)
            # The translated mixed rim is forced to cap (upper_bands()).
        elif star == (5, 5):
            assert len(layers) == 1
            panels = layers[0]['edge_words']
            assert panels[4:7] == ((4,)*4, (5,)*5, (4,)*4) and FACE[5:7] == (12, 12)
            assert pentagon_apex(((12, 12),))['strictly_convex_completions_of_pentagon_apex'] == 0
            fold = tri_cos(5, 12, 4, True)
            assert not any(outer_link((a, 5, b), (fold, fold))
                           for a, b in product(neighbors(12), repeat=2))
        else:
            assert star in ((3, 4, 3), (3, 5, 3)) and not layers
        summaries[','.join(map(str, star))] = len(layers)
    return summaries


def right_prism(witness):
    points, faces = first_slab(witness, FACE)
    base, word = faces[0]
    lower = [points[i] for i in base]
    n = len(base)
    assert all(z == 0 for _, _, z in lower)
    prism = lower + [(x, y, z+1) for x, y, z in lower]
    faces = [(list(range(n)), word), (list(range(n, 2*n)), word)]
    for i in range(n):
        j = (i+1) % n
        faces.append(([i, j, n+j, n+i], (4,)*4))
    return prism, faces


def census(*, include_retired=False):
    excluded = set() if include_retired else RETIRED
    first = layer_census(retired=RETIRED, include_retired=include_retired)
    ends = upper_bands()
    by_pattern = {row['pattern']: row for row in first['layers']}
    witnesses = planar_witnesses(by_pattern)
    projects = ('parquet-decagon-333-closures.json', 'parquet-octagon-closures.json') if include_retired else ()
    historical = {}
    for name in projects:
        for row in json.loads((OUTPUT / name).read_text())['types']:
            if any(canonical_face(tuple(f['angle_labels'])) == FACE for f in row['faces']):
                historical[row['unmarked_map_sha256']] = (name, row['pattern'])

    cases = []
    for witness in witnesses:
        pattern = witness['pattern']
        points, faces = first_slab(witness, FACE)
        rim, word = faces[-1]
        assert canonical_face(word) == by_pattern[pattern]['rim_word']
        if by_pattern[pattern]['rim_word'] not in excluded:
            cases.append(('3,3,3', pattern, 'immediate', None, points, faces))
        if pattern == ends['word_with_upper_band']:
            assert word == (6,)*6
            for parity, collapsed in product((0, 1), (False, True)):
                if (4,)*4 in excluded or ends['terminal_words'][collapsed] in excluded:
                    continue
                extended, upper = add_hex_band(points, rim, GROWING_BASE, parity, collapsed)
                cap = 'upper_band_two_triangles' if collapsed else 'upper_band_three_trapezoids'
                cases.append(('3,3,3', pattern, cap, parity, extended, faces[:-1]+upper))
            prism, walls = right_prism(witness)
            cases.append(('4,4', None, 'right_prism', None, prism, walls))

    with ctx.workprec(192):
        checks = other_belts(excluded)
        angles = {120//n: (-trig(n, True)[0], trig(n, True)[1]) for n in (3, 4, 6, 12)}
        codes, matched, rows = set(), set(), []
        for star, pattern, closure, parity, points, faces in cases:
            code = verified_code(points, faces, angles)
            assert code not in codes
            codes.add(code)
            fingerprint = sha256(repr(code).encode()).hexdigest()
            words = {canonical_face(w) for _, w in faces}
            retired = words & RETIRED
            row = {
                'belt': star, 'pattern': pattern, 'closure': closure, 'shrinking_parity': parity,
                'vertices': len(points), 'edges': sum(len(r) for r, _ in faces)//2,
                'facet_count': len(faces), 'excluded_face_words_present': sorted(retired),
                'unmarked_map_sha256': fingerprint,
                'faces': [{'vertices': ring, 'angle_labels': w} for ring, w in faces],
            }
            assert not retired or include_retired
            if retired:
                assert len(retired) == 1 and fingerprint in historical
                matched.add(fingerprint)
                row['previous_census'], row['previous_pattern'] = historical[fingerprint]
            rows.append(row)
        assert matched == historical.keys()

    new = [r for r in rows if not r['excluded_face_words_present']]
    belts = ('4,4', '5,5', '3,3,3', '3,4,3', '3,5,3')
    return {
        'seed': FACE, 'excluded_face_words': sorted(RETIRED), 'first_layer_census': first,
        'upper_band_census': ends, 'planar_witnesses': witnesses,
        ('other_belts_after_first_layer_without_exclusions' if include_retired else
         'other_belts_after_first_layer_with_exclusions'): checks,
        'types_by_belt': {b: {'all': sum(r['belt'] == b for r in rows),
                              'new': sum(r['belt'] == b for r in new)} for b in belts},
        'new_types_by_333_first_layer': dict(Counter(r['pattern'] for r in new if r['belt'] == '3,3,3')),
        'distinct_unmarked_closed_types': len(rows), 'new_unmarked_closed_types': len(new), 'types': rows,
    }


if __name__ == '__main__':
    print(json.dumps(census(include_retired=parse_include_retired()), indent=2))
