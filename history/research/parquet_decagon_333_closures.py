"""Closed unmarked types for the (3,3,3) belt on D=(6,12^4,6,12^4).

T/Z letters are read on the six shrinking edges, in directions 0,2,...,10
in units of pi/6. The missing seed edges are in directions 1 and 7.
Run with python3.10 research/parquet_decagon_333_closures.py.
"""
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from flint import ctx

from parquet_decagon_333_ends import add_hex_band, certify as upper_bands
from parquet_decagon_333_layers import layer_census
from parquet_decagon_333_witnesses import GROWING_BASE, verify as planar_witnesses
from parquet_eleven_333_layer import canonical_face, verified_slab_rings
from parquet_f_cap_witnesses import canonical_map, verify_geometry
from parquet_hp_outer import ball
from parquet_mixed_chains import trig


SEED = ((6,) + (12,)*4)*2
OUTPUT = Path(__file__).resolve().parents[1] / 'output'


def horizontal_face(ids, lengths):
    active = [i for i, length in enumerate(lengths) if length]
    word = tuple(12 // ((i-active[j-1]) % 12) for j, i in enumerate(active))
    return [ids[i] for i in active], word


def first_slab(witness, seed=SEED):
    lower, upper = witness['lower_direction_lengths'], witness['upper_direction_lengths']
    points = []
    walks = []
    for ring in verified_slab_rings(lower, upper):
        ids = []
        for point in ring:
            if point not in points:
                points.append(point)
            ids.append(points.index(point))
        walks.append(ids)
    base, rim = walks
    faces = [horizontal_face(base, lower)]
    assert canonical_face(faces[0][1]) == canonical_face(seed)
    for i in range(12):
        j = (i+1) % 12
        panel = list(dict.fromkeys((base[i], base[j], rim[j], rim[i])))
        if len(panel) == 3:
            labels = (3,)*3
        else:
            labels = (3,3,6,6) if i % 2 == 0 else (6,6,3,3)
        faces.append((panel, labels))
    faces.append(horizontal_face(rim, upper))
    return points, faces


def verified_code(points, faces, angles):
    boxes = [tuple(ball(v) for v in p) for p in points]
    verify_geometry((points, faces), (boxes, faces), angles)
    assert len(points) - sum(len(r) for r, _ in faces)//2 + len(faces) == 2
    return canonical_map(faces)


def census():
    controls = json.loads((OUTPUT/'parquet-octagon-closures.json').read_text())
    octagon = canonical_face(tuple(controls['seed']))
    retired = {tuple(word) for word in controls['excluded_face_words']} | {octagon}
    previous = {row['unmarked_map_sha256'] for row in controls['types']}
    first = layer_census()
    ends = upper_bands()
    expected = {r['pattern']: tuple(r['rim_word']) for r in first['layers']}
    seen, models, excluded = set(), [], []
    witnesses = planar_witnesses()
    assert {w['pattern'] for w in witnesses} == set(expected)
    with ctx.workprec(192):
        angles = {120//n: (-trig(n, True)[0], trig(n, True)[1]) for n in (3,4,6,12)}
        for w in witnesses:
            pattern = w['pattern']
            base_points, first_faces = first_slab(w)
            hexagon_or_rim, rim_word = first_faces[-1]
            assert canonical_face(rim_word) == canonical_face(expected[pattern])
            cases = [('immediate', base_points, first_faces)]
            if pattern == ends['word_with_upper_band']:
                assert rim_word == (6,)*6
                for collapsed in (False, True):
                    phases = []
                    for parity in (0, 1):
                        points, extra = add_hex_band(base_points, hexagon_or_rim, GROWING_BASE,
                                                     parity, collapsed)
                        phases.append((points, first_faces[:-1]+extra))
                    assert verified_code(*phases[0], angles) == verified_code(*phases[1], angles)
                    cases.append(('extra_band', *phases[0]))
            for closure, points, faces in cases:
                code = verified_code(points, faces, angles)
                fingerprint = sha256(repr(code).encode()).hexdigest()
                face_words = {canonical_face(word) for _, word in faces}
                if face_words & retired:
                    assert face_words & retired == {octagon} and fingerprint in previous
                    excluded.append({'pattern': pattern, 'retired_face': octagon,
                                     'octagon_unmarked_map_sha256': fingerprint})
                    continue
                assert code not in seen and fingerprint not in previous
                seen.add(code)
                models.append({
                    'pattern': pattern, 'closure': closure, 'first_rim_word': canonical_face(rim_word),
                    'terminal_face_word': canonical_face(faces[-1][1]),
                    'vertices': len(points), 'edges': sum(len(r) for r, _ in faces)//2,
                    'unmarked_map_sha256': fingerprint,
                    'faces': [{'vertices': cycle, 'angle_labels': word} for cycle, word in faces],
                })
    assert [r['pattern'] for r in excluded] == ['TTZTTZ']
    return {
        'seed': SEED, 'belt_at_both_120_degree_corners': (3,3,3),
        'counted_type': 'Unmarked facet incidences with cyclic corner labels, allowing reflection.',
        'previously_classified_face_words_excluded': sorted(retired),
        'first_layer_census': first, 'upper_band_census': ends,
        'planar_witnesses': witnesses, 'excluded_closed_controls': excluded,
        'closed_types_by_first_layer': dict(Counter(m['pattern'] for m in models)),
        'distinct_unmarked_closed_types': len(seen), 'types': models,
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
