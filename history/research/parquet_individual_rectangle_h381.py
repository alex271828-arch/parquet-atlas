"""Exclude the H381 pentagon belt by simultaneous links around its outer rim.

Run with Python 3.10 and python-flint 0.9 in the project's srp-filters
environment. The inputs are the five cyclic fans below and the five-face
palette. The computation uses no archive of polyhedra or saved search boxes.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product

from flint import ctx

from parquet_c5_five_rims import ADJACENT, LABELS, Belt, station_plan
from parquet_sixty_54444_first_cycle import LABELS as OUTER_LABELS
from parquet_sixty_54444_first_cycle import PAIRS, link_system


RING = ((3, 3, 3, 3), (3, 4, 4), (4, 3, 4), (4, 4, 3), (3, 5, 3))


def outer_rims(belt):
    """Keep every choice of whole faces, including distinct choices with the same rim."""
    stations = [
        {(left, edge, right): rim for left, edge, right, rim in rows}
        for rows in belt.stations
    ]
    options = [
        tuple(product(corner_words, edge_words))
        for corner_words, edge_words, _, _ in station_plan(RING)
    ]
    rims = []
    for choice in product(*options):
        corners, edges = zip(*choice)
        rim = []
        for j, station in enumerate(stations):
            next_corner = corners[(j + 1) % len(stations)]
            rim.extend(station[corners[j], edges[j], next_corner])
        rims.append(tuple(rim))
    assert len(rims) == 512
    return rims


def verify(precision):
    # The outer-link test permits a superset of the five-face palette.
    assert set(LABELS) <= set(OUTER_LABELS) and ADJACENT <= PAIRS
    with ctx.workprec(precision):
        belt = Belt(RING)
        all_rims = outer_rims(belt)
        pending = [(0, 0, all_rims)]
        tested = Counter()
        split = Counter()
        layer_counts = Counter()
        covered = Fraction(0)
        while pending:
            depth, index, rims = pending.pop()
            denominator = 1 << depth
            tested[depth] += 1
            # Begin with every fold cosine; bypass the computed projection.
            lo = -1 + Fraction(2 * index, denominator)
            hi = -1 + Fraction(2 * (index + 1), denominator)
            folds = belt.hinges(((0, 1),), one_interval=(lo, hi))
            survivors = []
            if folds is not None:
                # Local interval tests retain an unresolved link. When its two
                # neighbors have finite menus, both prescribed rim hinges must
                # occur in the same spherical link at this vertex.
                cyclic, _ = link_system(folds, both_flanks=True, finite=True)
                survivors = [rim for rim in rims if cyclic(rim)]
            if survivors:
                if depth >= 20:
                    raise RuntimeError(f"Unresolved cell {index}/{denominator}")
                split[depth] += 1
                layer_counts[depth] += len(survivors)
                for child in (2 * index + 1, 2 * index):
                    pending.append((depth + 1, child, survivors))
            else:
                covered += Fraction(1, denominator)
        assert covered == 1
        print("Initial basal fold cosine interval [-1,1]")
        print("First layers", len(all_rims))
        print("depth  visited  split  surviving layer occurrences")
        for depth in sorted(tested):
            print(f"{depth:5d} {tested[depth]:8d} {split[depth]:6d} {layer_counts[depth]:28d}")
        print("Closed cells visited", sum(tested.values()))
        print("Terminal excluded cells", sum(tested.values()) - sum(split.values()))
        print("Fraction of parameter interval excluded", covered)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--precision", type=int, default=160, help="Arb working precision in bits")
    verify(parser.parse_args().precision)
