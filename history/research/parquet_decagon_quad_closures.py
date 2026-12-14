"""Check the (3,m,3) belts of the symmetric decagon (6,12^4)^2 for m=4,5."""
import argparse
import json
from itertools import product

from parquet_decagon_333_layers import FACE, RETIRED, canonical_face
from parquet_layer_belts import layer_cycle
from parquet_layer_links import outer_link, outer_ring_ok
from parquet_mixed_chains import REAL, trig, tri_cos
from parquet_octagon_layers import orbit
from parquet_trivalent_survey import move_pattern, relabel


def corner_states(middle):
    if middle not in (4, 5):
        raise ValueError("expected middle label 4 or 5")
    flank = 2 * middle
    return ((3, middle, 3), (3, flank), (flank, 3), (3, flank), (flank, 3)) * 2


def census(middle):
    belt = corner_states(middle)
    flank = 2 * middle
    flank_angle = 180 - 360 // flank
    all_edges, all_corners, spokes = layer_cycle(FACE, belt)

    def allowed(domains):
        return tuple(tuple(w for w in domain if not w or canonical_face(w) not in RETIRED)
                     for domain in domains)

    edges, corners = allowed(all_edges), allowed(all_corners)
    if middle == 5:
        assert corners[0] == corners[5] == ((5,) * 5,)
    triangle, trapezoid = (3, 3, 3), (3, 3, 6, 6)
    for i in (2, 7):
        # The obstructed panel and its flanks are forced even before exclusions.
        assert all_edges[i - 1] == all_edges[i + 1] == ((flank,) * flank,)
        assert set(all_edges[i]) == {triangle, trapezoid}
        left, right = spokes[i][1], spokes[i + 1][0]
        assert left == right == tri_cos(3, flank, 12, True)
        # At the triangle apex a fourth sector would exceed the angle budget.
        assert 0 < 360 - (2 * flank_angle + 60) < 60
        assert left != tri_cos(3, flank, flank, True)
        assert not outer_link((flank, 3, flank), (left, right))
        # At a trapezoid tip only a single 60- or 90-degree sector fits.
        assert 90 < 360 - (flank_angle + 120) < 108
        cf, sf = trig(flank, True)
        c6, s6 = trig(6, True)
        gap = cf * c6 + sf * s6 * left
        assert gap == trig(12, True)[0] - cf and REAL.lt(gap, 0)
        assert not outer_link((flank, 6), (left,))

    group = tuple((k, d) for k in range(len(FACE)) for d in (1, -1)
                  if relabel(FACE, k, d) == FACE and move_pattern(belt, k, d) == belt)
    representatives = set()
    indexed = 0
    for panels in product(*edges):
        for corner_faces in product(*corners):
            indexed += 1
            representatives.add(min(orbit((panels, corner_faces), group)))
    # Cross-check the local proof on the entire outer ring of every representative.
    survivors = sum(outer_ring_ok(p, c, spokes) for p, c in representatives)
    assert survivors == 0
    return {
        'seed': FACE, 'corner_states': belt,
        'excluded_face_words': sorted(RETIRED),
        'edge_domain_sizes': list(map(len, edges)),
        'corner_domain_sizes': list(map(len, corners)),
        'seed_symmetries': group,
        'raw_after_exclusions_indexed': indexed,
        'raw_after_exclusions_up_to_symmetry': len(representatives),
        'obstructed_seed_edge_indices_zero_based': [2, 7],
        'after_outer_links_up_to_symmetry': survivors,
        'closed_types': [],
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('middle', choices=(4, 5), type=int)
    print(json.dumps(census(parser.parse_args().middle), indent=2))
