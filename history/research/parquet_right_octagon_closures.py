"""Closed convex parquet polyhedra containing A=(4,12^2,4,12^4), after ten exclusions.

Run with python3.10 research/parquet_right_octagon_closures.py.
The input exclusions belong to this step of the classification and are fixed.
"""
import json
from collections import Counter
from hashlib import sha256
from itertools import product

from flint import ctx

from parquet_decagon_333_closures import verified_code
from parquet_eleven_333_witnesses import verify_tiling
from parquet_face_domains import get_catalogue
from parquet_layer_links import angle, outer_link
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_right_octagon_belts import FACE, RETIRED, certify as ordinary_belts
from parquet_right_octagon_fives import FIVE, five_valent_arm_joins


def check_five_valent_belts(ordinary):
    joins = five_valent_arm_joins()
    ordinary_pairs = {tuple(sorted((a, b))) for a, _, b in ordinary}
    # Both ends of each even run expose the same angle and fold. Thus a
    # five-valent join must recur at the other right corner, unless the
    # same two runs also admit an ordinary join there.
    ordered_runs = set()
    for a, state, b in joins:
        assert state == FIVE and tuple(sorted((a, b))) not in ordinary_pairs
        assert len(a) == len(b) == 2 and a[0] == b[0] == 3
        # Short and long runs are distinguishable; reflection merely reverses each run.
        ordered_runs.update(((a[1], b[1]), (b[1], a[1])))
    catalogue = get_catalogue(RETIRED)
    assert set(catalogue.edge_words(3, 3)) == {(3, 3, 3), (3, 3, 6, 6)}
    for m in {long for _, long in ordered_runs}:
        # The four consecutive 150-degree stars alternate (3,m),(m,3).
        # Their middle edge has a 3--3 panel, flanked by two m--m panels.
        assert catalogue.edge_words(m, m) == ((m,)*m,)
        spoke = tri_cos(3, m, 12, True)
        # A triangle identifies the two spoke tips; a trapezoid has a
        # 120-degree sector at each tip. Neither permits a convex outer link.
        assert not outer_link((m, 3, m), (spoke, spoke))
        assert not outer_link((m, 6), (spoke,))
    return sorted(ordered_runs)


def check_prism_cap():
    # The eight rectangles have vertical spokes of common length. Their
    # rim is a translate of A. A single upper facet at any rim vertex
    # contains both rim edges and makes their horizontal plane supporting.
    # If there is a higher layer, each vertex therefore has two upper
    # sectors: the rectangular sectors already consume pi. Each upper
    # sector is strictly below 120 degrees by the remaining angle budget.
    folds = {}
    for f in (4, 12):
        pairs = [(a, b) for a, b in product((3, 4, 5), repeat=2)
                 if angle(f) < angle(a) + angle(b) < 1]
        folds[f] = [tri_cos(f, a, b, True) for a, b in pairs]
    # The upper face along a 4--12 rim edge would give the same dihedral
    # relative to the horizontal section at both ends of the edge.
    assert folds[4] and folds[12] and all(x != y for x, y in product(folds[4], folds[12]))
    # The vertical supporting planes confine the body to the prism over A.
    # Since it contains the full translated rim, the horizontal facet is exactly that octagon.


def prism_witness():
    lengths = (1, 2, 1, 0, 0, 1, 1, 1, 1, 1, 0, 0)
    certificate = 'STTSTTTS'
    verify_tiling(lengths, certificate)
    c, s = trig(12, True)
    u, v = REAL(1), REAL(0)
    x = y = REAL(0)
    base = []
    for length in lengths:
        if length:
            base.append((x, y))
        x, y = x + length*u, y + length*v
        u, v = -c*u - s*v, s*u - c*v
    assert x == y == 0 and len(base) == len(FACE)
    n = len(base)
    points = [(x, y, REAL(h)) for h in (0, 1) for x, y in base]
    faces = [(list(range(n)), FACE), (list(range(n, 2*n)), FACE)]
    for i in range(n):
        j = (i+1) % n
        faces.append(([i, j, j+n, i+n], (4,)*4))
    angles = {120//k: (-trig(k, True)[0], trig(k, True)[1]) for k in (4, 12)}
    code = verified_code(points, faces, angles)
    return {'name': 'right octagonal prism', 'vertices': len(points),
            'edges': sum(len(r) for r, _ in faces)//2, 'facet_count': len(faces),
            'base_lengths_in_30_degree_directions': lengths, 'height': 1,
            'base_unit_tiling': certificate,
            'unmarked_map_sha256': sha256(repr(code).encode()).hexdigest(),
            'faces': [{'vertices': r, 'angle_labels': w} for r, w in faces]}


def census():
    with ctx.workprec(192):
        ordinary = ordinary_belts()
        runs = check_five_valent_belts(ordinary['admissible_arm_joins'])
        counts = Counter(max(map(len, row['corner_states']))+1 for row in ordinary['belts'])
        counts[5] = len(runs)
        assert counts == {3: 1, 4: 4, 5: 12}
        row, = [r for r in ordinary['belts'] if r['after_outer_links']['indexed']]
        assert tuple(row['corner_states']) == ((4, 4),)*8
        assert row['survivors'] == [{'edge_words': ((4,)*4,)*8, 'corner_words': ((),)*8}]
        check_prism_cap()
        prism = prism_witness()
    return {'seed': FACE, 'excluded_face_words': sorted(RETIRED),
            'angular_belts_by_maximum_seed_degree': dict(sorted(counts.items())),
            'ordinary_belts': ordinary['belts'], 'five_valent_short_and_long_run_labels': runs,
            'one_layer_types_up_to_symmetry': 1, 'distinct_unmarked_closed_types': 1,
            'types': [prism]}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
