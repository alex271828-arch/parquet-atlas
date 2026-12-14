"""Construct every core with two full pentagonal wheels from two rotunda caps.

The cap and its decorations are defined independently of archived maps.
The final comparison identifies every full angle-labelled map with the
residual census and checks the complete set, including the seam symmetries.
"""
from collections import Counter, defaultdict
import gzip
from itertools import product
import json

from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import DATA, atomic_json, fingerprint

OUTPUT = DATA / 'parquet-pass-b-union'


def rotunda(side, rim, split):
    """An open pentagonal rotunda. A split moves a pentagon rim edge,
    clipping the adjacent tips of two lower triangles along that edge.
    """
    top = [100 + 10 * side + i for i in range(5)]
    middle = [105 + 10 * side + i for i in range(5)]
    faces = [(tuple(top), (5,) * 5)]
    for i in range(5):
        j = (i + 1) % 5
        left, right = rim[2*i:2*i+2]
        next_left = rim[2*j]
        faces.append(((top[i], top[j], middle[i]), (3,) * 3))
        ring = (top[i], middle[i], split.get(right, right),
                split.get(left, left), middle[i-1])
        faces.append((ring, (5,) * 5))
        vertices, angles = [middle[i]], [3]
        if next_left in split:
            vertices.extend((split[next_left], next_left))
            angles.extend((6, 6))
        else:
            vertices.append(next_left)
            angles.append(3)
        if right in split:
            vertices.extend((right, split[right]))
            angles.extend((6, 6))
        else:
            vertices.append(right)
            angles.append(3)
        faces.append((tuple(vertices), tuple(angles)))
    return faces


def decorated_seam(symbols):
    """0 leaves pentagon rims coincident; 1 and 2 clip the chosen cap."""
    rim = list(range(10))
    displaced = list(range(10, 20))
    moved = [{}, {}]
    intervening = []
    for i, symbol in enumerate(symbols):
        if symbol == 0:
            continue
        u, v = 2*i, 2*i+1
        side = moved[symbol-1]
        side.update({rim[u]: displaced[u], rim[v]: displaced[v]})
        ring = (rim[u], rim[v], displaced[v], displaced[u])
        intervening.append((ring, (3, 3, 6, 6)))
    return rotunda(0, rim, moved[0]) + rotunda(1, rim, moved[1]) + intervening


def whole_belt(kind, offset):
    upper = list(range(10))
    lower = list(range(10, 20))
    lower_cap = lower[offset:] + lower[:offset]
    faces = rotunda(0, upper, {}) + rotunda(1, lower_cap, {})
    for i in range(10):
        j = (i+1) % 10
        if kind == 'antiprism':
            faces.append(((upper[i], upper[j], lower[i]), (3, 3, 3)))
            faces.append(((upper[j], lower[i], lower[j]), (3, 3, 3)))
        else:
            ring = (upper[i], upper[j], lower[j], lower[i])
            if kind == 'rectangles':
                word = (4,) * 4
            elif kind == 'trapezoids' and offset % 2:
                # The two acute corners border a pentagon, the obtuse
                # pair a triangle. This alternates around the annulus.
                word = (3, 3, 6, 6) if i % 2 == 0 else (6, 6, 3, 3)
            else:
                raise ValueError((kind, offset))
            faces.append((ring, word))
    return faces


def seam_orbit(symbols):
    cab = tuple(3-s if s else 0 for s in symbols)
    return min(seq[i:] + seq[:i]
               for seq in (symbols, symbols[::-1], cab, cab[::-1])
               for i in range(len(symbols)))


def run():
    atlas = json.loads((OUTPUT / 'contact-atlas.json').read_bytes())
    ledger = json.loads((OUTPUT / 'ordinary-core-union.json').read_bytes())['fibers']
    wheel, = (row for row in atlas['classes']
              if row['component_names'] == ['pentagonal wheel'] * 2)
    wanted = set(wheel['cores'])
    with gzip.open(OUTPUT / 'residual-core-codes.json.gz', 'rt') as stream:
        canonical = {u: tuple(map(tuple, code)) for u, code in json.load(stream).items() if u in wanted}
    by_orbit = {}
    rows = {}
    source_counts = Counter()
    for symbols in product(range(3), repeat=5):
        faces = decorated_seam(symbols)
        code = map_code(faces, None)
        uid = fingerprint(code)
        assert canonical[uid] == code
        orbit = seam_orbit(symbols)
        assert by_orbit.setdefault(orbit, uid) == uid
        source_counts[uid] += 1
        rows[uid] = dict(construction='decorated seam', representative=orbit,
                         facets=len(faces), pass_types=ledger[uid]['types'])
    assert len(set(by_orbit.values())) == len(by_orbit) == len(rows) == 22
    for uid, size in source_counts.items():
        rows[uid]['labelled_seams'] = size
    for kind, offset in (('rectangles', 0), ('rectangles', 1), ('trapezoids', 1), ('antiprism', 0)):
        faces = whole_belt(kind, offset)
        code = map_code(faces, None)
        uid = fingerprint(code)
        assert canonical[uid] == code and uid not in rows
        rows[uid] = dict(construction=kind, rim_shift=offset, facets=len(faces), pass_types=ledger[uid]['types'])
        if kind == 'antiprism':
            assert map_code(whole_belt(kind, 1), None) == code
    assert set(rows) == wanted
    count = sum(r['pass_types'] for r in rows.values())
    assert count == wheel['pass_types']
    by_kind = defaultdict(Counter)
    for r in rows.values():
        by_kind[r['construction']].update(cores=1, pass_types=r['pass_types'])
    return dict(description='All residual ordinary cores whose pentagon-contact graph consists of two full pentagonal wheels.',
                cap='Pentagonal rotunda, retaining all 16 nonbasal faces. Rim edges alternate between a triangle and a pentagon.',
                constructions=dict(partial='Glue like rim edges. At each of the five pentagon-pentagon edges use 0, 1, or 2 (unchanged, trapezoid clipped into the first cap, trapezoid clipped into the second).',
                                   band='Separate the rotundas by a decagonal ring of rectangles in either relative rim phase, a ring of ten trapezoids alternating directions with acute pairs against pentagons, or a decagonal antiprism.'),
                all_labelled_seams=3**5, seam_orbits=len(by_orbit), cores=len(wanted), pass_types=count,
                by_construction=by_kind, members=rows)


if __name__ == '__main__':
    r = run()
    atomic_json(OUTPUT / 'birotunda-core-genetics.json', r)
    print(r['by_construction'], r['cores'], r['pass_types'])
