"""Local angle belts with a quadrivalent corner at the octagon (6^2,12^2)^2.

Run with Python 3.10 and python-flint. Each star lists the nonseed sectors
from the incoming to the outgoing seed edge. Reversal reverses each star.
Corner angles are alpha_n = pi - 2*pi/n. Each row represents a type even
if the same stars admit a continuous range of dihedral angles.
"""

import json
from collections import Counter

from parquet_octagon_all_quad import all_quadrivalent_rings
from parquet_octagon_anchored import FACE, anchored_rings
from parquet_trivalent_survey import exact_rings, move_pattern, relabel


def census():
    anchored = anchored_rings()
    fully_trivalent = {r for r in anchored if all(len(s) == 2 for s in r)}
    assert fully_trivalent == exact_rings(FACE)
    all_quad = all_quadrivalent_rings()
    assert anchored.isdisjoint(all_quad)
    rings = (anchored - fully_trivalent) | all_quad

    symmetries = [(k, d) for d in (1, -1) for k in range(len(FACE))
                  if relabel(FACE, k, d) == FACE]
    assert symmetries == [(0,1), (4,1), (1,-1), (5,-1)]

    # At a T triangle tip the opposite octagon meets three 60-degree
    # sectors. Each surviving Z edge is the common edge of the two
    # 150-degree corners, adjoining a 120-degree trapezoid sector.
    known = (((3,3,3), (3,3,3), (3,6), (6,3)) * 2)
    assert known in rings
    rows, totals = [], []
    for count in range(1, len(FACE)+1):
        indexed = {p for p in rings if sum(len(s) == 3 for s in p) == count}
        fixed = []
        for k,d in symmetries:
            moved = {p: move_pattern(p,k,d) for p in indexed}
            assert set(moved.values()) == indexed
            fixed.append(sum(p == q for p,q in moved.items()))
        remaining = indexed.copy()
        representatives = []
        while remaining:
            p = min(remaining)
            orbit = {move_pattern(p,k,d) for k,d in symmetries}
            assert orbit <= remaining
            remaining -= orbit
            representatives.append({
                'corner_states': p, 'indexed_orbit_size': len(orbit),
                'quadrivalent_corners': count,
                'quadrivalent_seed_labels': [f for f,s in zip(FACE,p) if len(s)==3],
                'known_TZTTZT_octagonal_face': known in orbit,
            })
        assert len(representatives)*len(symmetries) == sum(fixed)
        totals.append({'quadrivalent_corners': count, 'indexed': len(indexed),
                       'fixed_by_symmetry': fixed, 'up_to_symmetry': len(representatives)})
        rows.extend(representatives)
    assert sum(r['known_TZTTZT_octagonal_face'] for r in rows) == 1
    assert sum(r['indexed_orbit_size'] for r in rows) == len(rings)
    by_valence = Counter((r['quadrivalent_seed_labels'].count(6),
                          r['quadrivalent_seed_labels'].count(12)) for r in rows)
    return {
        'face': FACE,
        'scope': 'Cyclic corner stars admitting simultaneous strict convex links and equal '
                 'dihedrals along each seed edge. Adjacent panel endpoint labels must '
                 'occur consecutively in an allowed face word.',
        'symmetries_offset_direction': symmetries,
        'mixed_indexed': len(rings), 'mixed_up_to_symmetry': len(rows),
        'all_valences_up_to_symmetry': len(rows) + len(fully_trivalent),
        'counts_by_quadrivalent_corners': totals,
        'counts_by_quadrivalent_seed_angles': [
            {'at_120_degrees': a, 'at_150_degrees': b, 'up_to_symmetry': n}
            for (a,b), n in sorted(by_valence.items())
        ],
        'belts': rows,
    }


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
