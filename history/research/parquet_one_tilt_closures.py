"""Full face-word checks and exact witnesses for the one-tilted belts of H and O.

Run with python3.10 research/parquet_one_tilt_closures.py. The universal
closure argument is in parquet_one_tilt_closures.tex. The coordinate
examples below certify existence and distinguish the unmarked types.
"""
import json
from hashlib import sha256

from flint import ctx

from parquet_f_cap_witnesses import (
    add, canonical_map, capped_prism, left, scale, trig_tables, verify_geometry,
)
from parquet_face_domains import get_catalogue


H = (3, 30, 5, 5, 5, 30)
O = (3, 30, 30, 6, 6, 30, 5, 30)
TILT = 3
WIDTH = 2
# For s=2, each example specifies (height, decrease in both dimensions).
CASES = {
    'rectangular_end': (2, 1),
    'square_pyramid': (2, 2),
    'vertical_ridge': (3, 2),
    'horizontal_ridge': (1, 1),
}


def upper_words(seed, catalogue):
    # All n upper rectangle tips occur in order. The chain from v4 to v3
    # follows the n-1 upright walls; its n-2 internal labels are known.
    n = len(seed)
    internal = tuple(seed[(TILT+offset) % n] for offset in range(2, n))
    a, b = internal[:2]
    readings = [w for w in catalogue.edge_words(a, b) if w[:n-2] == internal]
    candidates = [w for w in readings if len(w) >= n]
    if seed == H:
        # Both shoulders lie in vertical supporting wedges of opening
        # 108 degrees + atan(sqrt(2)), which is strictly below 168 degrees.
        assert all((w[-1], w[n-2]) == (30, 30) for w in candidates if len(w) > n)
        candidates = [w for w in candidates if w[-1] != 30 and w[n-2] != 30]
    assert candidates == [internal + (seed[TILT], seed[(TILT+1) % n])]
    return {'known_internal_chain': internal, 'all_rooted_readings': readings,
            'forced_upper_word': candidates[0]}


def base_vertices(seed, trig):
    # Exterior equilateral triangle on the first edge of a clockwise
    # regular pentagon. For O the third edge also carries a one-row
    # trapezoid of unit equilateral triangles (bases 3 and 2).
    side = 2 if seed == H else 3
    _, zero = trig[0]
    directions = [trig[(-24*i) % 120] for i in range(5)]
    pentagon = []
    p = (zero, zero)
    for direction in directions:
        pentagon.append(p)
        p = add(p, scale(direction, side))
    apex = add(pentagon[0], scale(trig[20], side))
    if seed == H:
        return [apex, *pentagon[1:], pentagon[0]]
    d = directions[2]
    outer_left = add(pentagon[2], add(scale(d, trig[20][0]), scale(left(d), trig[20][1])))
    outer_right = add(outer_left, scale(d, WIDTH))
    return [apex, pentagon[1], pentagon[2], outer_left, outer_right,
            pentagon[3], pentagon[4], pentagon[0]]


def census():
    catalogue = get_catalogue()
    caps = catalogue.edge_words(3, 3)
    walls = catalogue.edge_words(4, 4)
    assert caps == ((3, 3, 3), (3, 3, 6, 6))
    assert walls == ((4, 4, 4, 4), (4, 4, 12, 3, 12), (4, 4, 12, 6, 6, 12))
    types, checks, seen = [], {}, set()
    with ctx.workprec(192):
        exact, balls = trig_tables()
        def interior_cos(n):
            return -balls[120//n][0]

        for label in set(H) | set(O):
            gap = interior_cos(label)/2
            assert all(not gap.overlaps(interior_cos(n)) for n in (3, 4, 5))
        cos_theta = 1/(2*balls[10][0])
        sin_theta = 2*balls[15][0]*cos_theta
        assert interior_cos(5)*cos_theta - balls[24][1]*sin_theta > interior_cos(30)

        for name, seed in (('H', H), ('O', O)):
            checks[name] = upper_words(seed, catalogue)
            base = base_vertices(seed, exact)
            approximate_base = base_vertices(seed, balls)
            for kind, (height, decrease) in CASES.items():
                cap = {TILT: (WIDTH, decrease)}
                model = capped_prism(base, seed, height, cap, exact)
                enclosure = capped_prism(approximate_base, seed, height, cap, balls)
                verify_geometry(model, enclosure, exact)
                vertices, faces = model
                for i in range(len(seed)):
                    other = sorted(word[ring.index(i)] for ring, word in faces[1:] if i in ring)
                    assert other == ([3, 3, 4] if i in (TILT, TILT+1) else [4, 4])
                # One cap panel shares the tilted seed edge. A second cap
                # panel shares the vertical shoulder edge and meets the seed
                # only at that shoulder. Their side counts distinguish the ridges.
                def cap_panel_size(a, b):
                    ring, = (r for r, word in faces if a in r and b in r and word in caps)
                    return len(ring)

                panel_sizes = (cap_panel_size(TILT, TILT+1),
                               cap_panel_size(TILT, TILT+len(seed)))
                assert panel_sizes == (3 if WIDTH == decrease else 4,
                                       3 if height == decrease else 4)
                edges = sum(len(r) for r, _ in faces)//2
                assert len(vertices) - edges + len(faces) == 2
                code = canonical_map(faces)
                assert code not in seen
                seen.add(code)
                types.append({'seed': name, 'cap': kind, 'prism_height': height,
                              'terminal_side_decrease': decrease,
                              'bottom_and_vertical_cap_panel_sizes': panel_sizes, 'V': len(vertices),
                              'E': edges, 'F': len(faces),
                              'unmarked_map_sha256': sha256(repr(code).encode()).hexdigest(),
                              'faces': [{'vertices': r, 'angle_labels': w} for r, w in faces]})
    return {'seeds': {'H': H, 'O': O}, 'tilted_edge_index': TILT,
            'witness_wall_width': WIDTH, 'rooted_upright_panel_words': walls,
            'rooted_cap_panel_words': caps, 'opposite_facet_checks': checks,
            'distinct_unmarked_types_per_seed': {name: sum(row['seed'] == name for row in types)
                                                 for name in checks}, 'types': types}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
