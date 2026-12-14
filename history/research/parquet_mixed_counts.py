"""Count degree-3/4 corner patterns and face-word-compatible rings by valence.

Use python3.10 with python-flint. Stars record (left,right) or
(left,middle,right), with the marked face in the complementary sector.
Face words are existential witnesses; only corner labels are counted.
"""

import json
from collections import Counter
from functools import cache

from parquet_trivalent_ring import ANGLE, DEN, FACE, LABELS, stars, totals
from parquet_trivalent_survey import NEIGHBORS


@cache
def mixed_stars(face):
    result = list(stars(face))
    for left in LABELS:
        for middle in LABELS:
            partial = ANGLE[face] + ANGLE[left] + ANGLE[middle]
            for right in LABELS:
                total = partial + ANGLE[right]
                if total >= 2 * DEN:
                    break
                if 2 * max(ANGLE[face], ANGLE[left], ANGLE[middle], ANGLE[right]) < total:
                    result.append((left, middle, right))
    return tuple(result)


def add_corner(paths, candidates, weight, match_words):
    # Record only the last right label and the number of 4-valent vertices.
    available = Counter()
    for (right, k), count in paths.items():
        if match_words:
            for left in NEIGHBORS[right]:
                available[left, k] += count
        else:
            available[None, k] += count
    following = Counter()
    for s in candidates:
        shift = weight if len(s) == 3 else 0
        for k in range(len(FACE) + 1 - shift):
            count = available[s[0] if match_words else None, k]
            if count:
                following[s[-1], k + shift] += count
    return following


def row_counts(match_words, reflect):
    # The mark removes rotations. Its reflection fixes corner 0 and exchanges
    # the endpoints of edge 4, which automatically have the same face label.
    if reflect:
        word = FACE[:5]
        initial = [s for s in mixed_stars(word[0]) if s == s[::-1]]
    else:
        # Start the ordinary trace at a 30-corner, which has few initial states.
        word = FACE[1:] + FACE[:1]
        initial = mixed_stars(word[0])
    counts = Counter()
    for start in initial:
        paths = {(start[-1], int(len(start) == 3)): 1}
        for label in word[1:]:
            paths = add_corner(paths, mixed_stars(label), 2 if reflect else 1, match_words)
        for (right, k), count in paths.items():
            if reflect or not match_words or start[0] in NEIGHBORS[right]:
                counts[k] += count
    return counts


def census():
    result = {"face": FACE, "corner_choices": {}, "by_number_of_quadrivalent_vertices": {}}
    for f in sorted(set(FACE)):
        counts = Counter(len(s) + 1 for s in mixed_stars(f))
        result["corner_choices"][f] = dict(sorted(counts.items()))
    for match, key in ((False, "stars"), (True, "face_words")):
        oriented = row_counts(match, False)
        reflected = row_counts(match, True)
        for k in range(10):
            row = result["by_number_of_quadrivalent_vertices"].setdefault(k, {})
            row[key] = totals(oriented[k], reflected[k])
    return result


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
