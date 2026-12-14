"""Run the degree-3/4 belt experiment on the marked nine-sided face.

Run with Python 3.10 and python-flint 0.9. The JSON includes all surviving
corner words and the interior dihedral in degrees on edge i -> i+1.
"""

import json
import math
from itertools import product

from parquet_all_four import certify
from parquet_mixed_chains import (
    FACE, Undecided, census as count_anchored, chain_fold, edge_admits, reflect, tri_cos,
)
from parquet_mixed_counts import census as count_patterns, mixed_stars
from parquet_mixed_edge_ranges import census as count_edge_ranges
from parquet_trivalent_ring import LABELS


RIGHT = (4, 4)


def last_fold(history, exact=False):
    # The first entry is the known trivalent 30 at index 1. A later
    # trivalent corner restarts propagation with its own exact outgoing fold.
    start = max(i for i, state in enumerate(history) if len(state) == 2)
    return chain_fold(1 + start, history[start:], exact)


def half_belts():
    histories = [(RIGHT,)]
    sizes = []
    for f in FACE[2:5]:
        extended = []
        for history in histories:
            incoming, _ = last_fold(history)
            for state in mixed_stars(f):
                if not edge_admits(history[-1][-1], state[0]):
                    continue
                new = history + (state,)
                if len(state) == 2:
                    if not incoming.overlaps(tri_cos(f, *state, False)):
                        continue
                    if last_fold(history, True)[0] != tri_cos(f, *state, True):
                        continue
                else:
                    try:
                        outgoing = last_fold(new)
                    except Undecided:
                        outgoing = last_fold(new, True)
                    if outgoing is None:
                        continue
                extended.append(new)
        histories = extended
        sizes.append(len(histories))
    return histories, sizes


def join_halves(halves):
    rings = set()
    for left, right in product(halves, repeat=2):
        if not edge_admits(left[-1][-1], right[-1][-1]):
            continue
        if left != right:
            if not last_fold(left)[0].overlaps(last_fold(right)[0]):
                continue
            if last_fold(left, True)[0] != last_fold(right, True)[0]:
                continue
        ring = (RIGHT,) + left + tuple(s[::-1] for s in reversed(right))
        rings.add(min(ring, reflect(ring)))
    return rings


def dihedrals(ring):
    # The local window certificate forces corner 0 to be trivalent.
    assert len(ring[0]) == 2
    folds = []
    for i, state in enumerate(ring):
        if len(state) == 2:
            start = i
        cosine, sine = chain_fold(start, ring[start:i+1], False)
        folds.append(round(math.degrees(math.atan2(float(sine), float(cosine))), 7))
    return folds


def census():
    window = certify()
    raw = count_patterns()
    ranges = count_edge_ranges()
    anchored = count_anchored()
    halves, sizes = half_belts()
    joined = join_halves(halves)
    assert joined == set(anchored["anchored_survivors"])
    rows = raw["by_number_of_quadrivalent_vertices"]
    for k, row in rows.items():
        row["pairwise_dihedral_ranges"] = ranges[k]
        if k < len(FACE):
            entry = anchored["by_quadrivalent_count"][k]
            row["joint_dihedrals"] = {key: entry[key] for key in ranges[k]}
        else:
            # certify() establishes that the three vertices of the window must be trivalent.
            row["joint_dihedrals"] = dict.fromkeys(ranges[k], 0)
    survivors = []
    for ring in sorted(joined, key=lambda r: sum(len(s) == 3 for s in r)):
        survivors.append({
            "corner_states": ring,
            "degree_four_indices": [i for i, s in enumerate(ring) if len(s) == 3],
            "interior_dihedrals_degrees_approx": dihedrals(ring),
        })
    return {
        "face": FACE,
        "allowed_corner_labels_inclusive": [min(LABELS), max(LABELS)],
        "convention": "Index 0 is the unique 5. Each state lists (left,right) or "
                      "(left,middle,right) neighboring face-corner labels. Each tested "
                      "edge must have a face-word witness. Reflections are identified.",
        "by_number_of_degree_four_vertices": rows,
        "totals_up_to_reflection": {
            key: sum(row[key]["up_to_reflection"] for row in rows.values()) for key in rows[0]
        },
        "window_at_indices_8_0_1": window,
        "half_belt_counts_after_indices_2_3_4": sizes,
        "survivors": survivors,
    }


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
