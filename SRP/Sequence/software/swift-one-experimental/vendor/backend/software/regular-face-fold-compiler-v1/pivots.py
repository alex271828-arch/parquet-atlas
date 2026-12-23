"""Certify that three sphere centers are noncollinear in every proper realization."""
from functools import lru_cache
from pathlib import Path
import sys

# The project wrapper computes exact real algebraic numbers with FLINT qqbar.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'srp-realizations-v0.1'))
from algebraic import chord


PAIRS = ((0, 1), (0, 2), (1, 2))


def _chord_kind(a, b, dist):
    value = dist.get((a, b))
    if value is None:
        value = dist.get((b, a))
    if value is None:
        return None
    n, gap = value
    gap = min(gap % n, -gap % n)
    if gap == 0:
        raise ValueError('A chord between distinct vertices must have positive length')
    return (3, 1) if gap == 1 else (n, gap)


@lru_cache(maxsize=None)
def _certificate(target_kinds, center_kinds):
    radii2 = [chord(*kind) for kind in target_kinds]
    if radii2[0] == radii2[1] == radii2[2]:
        # Distinct points on one sphere cannot be collinear.
        return 'three equal radii'

    squared = [None if kind is None else chord(*kind) for kind in center_kinds]
    if all(d is not None for d in squared):
        ab, ac, bc = squared
        gram4 = 4 * ab * ac - (ab + ac - bc) * (ab + ac - bc)
        if gram4.sign() > 0:
            return 'positive center triangle'

    for middle in range(3):
        incident = [(a if b == middle else b, d) for (a, b), d in zip(PAIRS, squared)
                    if d is not None and middle in (a, b)]
        if len(incident) != 2:
            continue
        (a, da), (b, db) = incident
        # Distinct collinear points equidistant from the middle center must
        # be opposite ends of a diameter about it. Apply the midpoint identity.
        if da == db and radii2[a] + radii2[b] != 2 * (radii2[middle] + da):
            return 'midpoint incompatibility'
    return None


def safe_pivot(centers, target, dist):
    """Return a coverage-safe lift reason, or None when collinearity remains possible.

    dist maps pairs of vertex labels to regular-polygon chord types (n, gap).
    Each entry must be a proved squared-distance constraint encoded as a chord type.
    The argument uses distinctness of vertices in a proper realization.
    """
    if len(centers) != 3 or len({*centers, target}) != 4:
        return None
    radii = tuple(_chord_kind(target, v, dist) for v in centers)
    if any(kind is None for kind in radii):
        return None
    pairs = tuple(_chord_kind(centers[i], centers[j], dist) for i, j in PAIRS)
    return _certificate(radii, pairs)
