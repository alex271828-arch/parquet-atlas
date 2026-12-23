"""Dissect a planar unit-edge disk using only its rim vertices."""

from functools import lru_cache

import numpy as np
from scipy.spatial.distance import cdist
from shapely.geometry import LineString, Point


def canonical_cycle(cycle):
    word = tuple(cycle)
    start = word.index(min(word))
    word = word[start:] + word[:start]
    return min(word, word[:1] + word[:0:-1])


@lru_cache(maxsize=128)
def _regular_distances(n):
    offsets = np.arange(n)
    return abs(np.sin(np.subtract.outer(offsets, offsets) * np.pi / n)) / np.sin(np.pi / n)


def cap_tilings(cycle, projected, disk, tolerance):
    """Return every unit regular dissection as a sorted tuple of labelled face cycles."""
    coords = projected[list(cycle)]
    n = len(coords)
    distances = cdist(coords, coords)

    def regular(vertices):
        measured = distances[np.ix_(vertices, vertices)]
        return np.max(abs(measured - _regular_distances(len(vertices)))) <= tolerance

    ring = tuple(range(n))
    if regular(ring):
        # Every diagonal in a regular unit polygon is longer than one.
        return ((canonical_cycle(cycle),),)

    chords = set()
    for i in range(n):
        for j in range(i + 2, n):
            if (i == 0 and j == n - 1) or abs(distances[i, j] - 1) > tolerance:
                continue
            line = LineString(coords[[i, j]])
            if not disk.covers(line):
                continue
            if any(line.distance(Point(x)) <= tolerance
                   for k, x in enumerate(coords) if k not in (i, j)):
                continue
            chords.add((i, j))

    # Any multi-face tiling has an interior unit chord joining two boundary
    # vertices. Splitting there gives two smaller independent tiling problems.
    # Chords inside a subdisk cannot cross its sibling's separating chord.
    @lru_cache(maxsize=None)
    def dissect(vertices):
        if regular(vertices):
            face = canonical_cycle(cycle[k] for k in vertices)
            return ((face,),)
        answers = set()
        for i, a in enumerate(vertices):
            for j in range(i + 2, len(vertices)):
                if (i == 0 and j == len(vertices) - 1) or (a, vertices[j]) not in chords:
                    continue
                for left in dissect(vertices[i : j + 1]):
                    for right in dissect(vertices[: i + 1] + vertices[j:]):
                        answers.add(tuple(sorted(left + right)))
        return tuple(sorted(answers))

    return dissect(ring)
