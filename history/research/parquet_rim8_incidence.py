"""Two necessary bridge tests on the octagonal rims of the (3,6,6,6,6) belt."""

import json
from collections import Counter
from itertools import product
from pathlib import Path

from parquet_face_domains import CLASSIFIED_NONCONSTANT, get_catalogue
from parquet_trivalent_ring import same_dihedral


CATALOGUE = get_catalogue(CLASSIFIED_NONCONSTANT)
ROOT = Path(__file__).resolve().parents[1]


def reverse_arc(arc):
    return tuple(state[::-1] for state in arc[::-1])


def rim_orbits(paths):
    reverse = [paths.index(reverse_arc(path)) for path in paths]
    for a, b, c in product(range(len(paths)), repeat=3):
        if (a, b, c) <= (reverse[c], reverse[b], reverse[a]):
            yield a, b, c


def bridge_test(left, middle, right, n=8):
    """Apply the forced-edge and forced-trihedral tests in either orientation."""
    segment = (left[-1], *middle, right[0])
    rooted = [word for word in CATALOGUE.corner_words(segment[0])
              if word[:len(segment)] == segment]
    assert rooted
    before, after = left[-2], right[1]
    if all(len(word) == len(segment) for word in rooted):
        # The two ends of the bridge's remaining edge see the same
        # outside facet. Their labels must be consecutive on that facet.
        if not CATALOGUE.admits_edge(before, after):
            return "forced_edge"
    if before == after == 4 and {left[-1], right[0]} == {3, 6}:
        # Exactly one bridge vertex remains. Both outer neighbors are
        # rectangles, because 4 occurs only on the constant word.
        assert all(word[len(segment):] == (6,) for word in rooted)
        assert CATALOGUE.corner_words(4) == ((4, 4, 4, 4),)
        # 120+90+90=300; every further sector would eliminate the defect.
        # The endpoint whose bridge label is 6 has state (4,6) or (6,4)
        # on its side panel, so the third face there has label n.
        d_state = left[::-1] if left[-1] == 6 else right
        assert d_state == (6, 4)
        assert not same_dihedral((6, 4, 4), (6, 4, n))
        return "forced_fold"
    return "passes"


def census(paths=None):
    if paths is None:
        with (ROOT / "output/parquet-sixty-acute-rims.json").open() as arcs:
            paths = next(row["paths"] for row in json.load(arcs) if row["n"] == 8)
        paths = [tuple(map(tuple, path)) for path in paths]
    counts = Counter()
    survivors = []
    for ids in rim_orbits(paths):
        arcs = [paths[i] for i in ids]
        if not any(len(state) == 3 for arc in arcs for state in arc):
            continue
        outcomes = [bridge_test(arcs[i][-1], middle, arcs[(i+1) % 3][0])
                    for i, middle in enumerate(((6, 6), (6, 6), (3,)))]
        if "forced_edge" in outcomes:
            counts["forced_edge"] += 1
        elif "forced_fold" in outcomes:
            counts["forced_fold"] += 1
        else:
            survivors.append(ids)
    assert (sum(counts.values()) + len(survivors), counts["forced_edge"],
            counts["forced_fold"], len(survivors)) == (484, 285, 153, 46)
    return {
        "angle_rims_with_a_quadrivalent_corner": 484,
        "excluded_by_forced_edge": counts["forced_edge"],
        "further_excluded_by_forced_fold": counts["forced_fold"],
        "passing_both_necessary_bridge_tests": len(survivors),
        "zero_based_paths": paths,
        "surviving_path_triples": survivors,
    }


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
