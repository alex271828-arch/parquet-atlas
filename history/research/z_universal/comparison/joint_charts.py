"""Outer boxes for all interior dihedral cosines of a pass Z vertex.

Sector j of the spherical link lies between rays j and j+1.  A box lists
one bit mask per ray, in this same order.  The masks within one box are
simultaneous bounds.  Taking their union separately loses information.
"""
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'z_core_pilot'))
from eight_tri_links import bin_range, charts


@cache
def _cover(word, bins, grid):
    # charts uses outward dyadic bounds.  bin_range includes BOTH cells at
    # an exact boundary, even when the interval consists of a single point.
    unique = set()
    for intervals in charts(word, grid):
        ranges = [bin_range(x, bins) for x in intervals]
        if all(lo <= hi for lo, hi in ranges):
            unique.add(tuple((1 << (hi + 1)) - (1 << lo) for lo, hi in ranges))
    return tuple(sorted(unique))


@cache
def boxes(word: str, bins: int, grid: int) -> tuple[tuple[int, ...], ...]:
    """Return a covering by joint masks, starting at the ray before word[0].

    bins subdivides [-1,1] for matching at the ends of an edge.  grid
    subdivides each independent parameter of the spherical link.
    """
    n = len(word)
    if not 3 <= n <= 5 or any(c not in '3456' for c in word):
        raise ValueError('expected three to five sector labels from 3456')
    if bins < 1 or grid < 1:
        raise ValueError('bins and grid must be positive')

    # Use one chart per unoriented cyclic word.  In reverse order the
    # incoming ray of a sector is its original OUTGOING ray, one slot later.
    canonical, reverse, start = min(
        (oriented[i:] + oriented[:i], rev, i)
        for rev, oriented in enumerate((word, word[::-1])) for i in range(n))
    rows = _cover(canonical, bins, grid)
    if not reverse and start == 0:
        return rows
    # Canonical ray j corresponds to original ray ±(start+j).
    source = tuple(((-i if reverse else i) - start) % n for i in range(n))
    return tuple(tuple(row[j] for j in source) for row in rows)
