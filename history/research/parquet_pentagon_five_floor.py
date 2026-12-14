"""Exclude degree-five floor corners when the apex of P has degree at most four."""
from collections import Counter

from parquet_hp_window import boundary_transfer
from parquet_mixed_chains import REAL
from parquet_pentagon_bounds import incoming_folds, overlap


def roof_allows(left, apex, right):
    """Can the three stars share their folds on the two roof edges, in seed order?"""
    left_range = incoming_folds(12, left[::-1])
    right_range = incoming_folds(12, right)
    apex_range = incoming_folds(3, apex)
    if not overlap(left_range, apex_range):
        return False
    if len(apex) == 2:
        # A trivalent link fixes both incident folds.
        return overlap(incoming_folds(3, apex[::-1]), right_range)

    # For a strict quadrivalent link the transfer is continuous and decreasing.
    # A nondegenerate intersection is open at both ends. If the left eave is
    # trivalent, the intersection is a single admissible fold, strictly inside
    # the apex domain. The output is then a singleton too.
    a, b = left_range
    c, d = apex_range
    low = a if REAL.gt(a, c) else c
    high = b if REAL.lt(b, d) else d
    result = (boundary_transfer(3, apex, high), boundary_transfer(3, apex, low))
    return overlap(result, right_range)


def check_five_floor(candidates):
    """Certify the roof obstruction in every residual ring with an ordinary apex."""
    windows = Counter((ring[-1], ring[0], ring[1]) for ring in candidates if len(ring[0]) < 4)
    assert sum(windows.values()) == 107
    assert all(len(apex) == 3 for _, apex, _ in windows)
    assert all(not roof_allows(*window) for window in windows)
    return {'rings_before_roof_test': sum(windows.values()),
            'distinct_oriented_roof_windows': len(windows), 'rings_after_roof_test': 0}
