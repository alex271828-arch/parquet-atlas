"""Allowed parquet face words at a marked corner or directed edge."""

from collections import defaultdict
from functools import cache


# Pryakhin, Lemma 1, p. 111, in his printed order with constant words omitted.
FACES = (
    (3, 30, 5, 5, 5, 30),
    (3, 30, 5, 30, 3, 30, 30),
    (6, 6, 30, 5, 5, 5, 30),
    (3, 30, 30, 6, 6, 30, 5, 30),
    (6, 6, 30, 5, 30, 6, 6, 30, 30),
    (3, 6, 3, 6),
    (3, 3, 6, 6),
    (3, 6, 6, 6, 6),
    (3, 12, 4, 4, 12),
    (6, 6, 12, 4, 4, 12),
    (4, 12, 12, 4, 12, 6, 12),
    (4, 12, 12, 4, 12, 12, 12, 12),
    (3, 12, 12, 3, 12, 12),
    (3, 12, 12, 6, 6, 12, 12),
    (6, 6, 12, 12, 6, 6, 12, 12),
    (6, 12, 12) * 3,
    (6, 12, 12, 6) + (12,) * 6,
    (6,) + (12,) * 10,
    ((6,) + (12,) * 4) * 2,
)


def relabel(cycle, offset, direction):
    return tuple(cycle[(offset + direction * i) % len(cycle)] for i in range(len(cycle)))


@cache
def canonical_face(word):
    """Lexicographically least reading of an unoriented cyclic face word."""
    least = min(word)
    if all(a == least for a in word):
        return word
    return min(reading[i:] + reading[:i]
               for reading in (word, word[::-1])
               for i, a in enumerate(reading) if a == least)


# Completed seed cases, for searches restricted to the remaining face types.
CLASSIFIED_NONCONSTANT = frozenset(canonical_face(word) for word in (
    *(face for face in FACES if 30 in face),
    (6,) + (12,) * 10,
    (6, 6, 12, 12) * 2,       # Q
    ((6,) + (12,) * 4) * 2,   # D
    (6, 12, 12, 6) + (12,) * 6,  # E
    (6, 12, 12) * 3,          # N
    (4, 12, 12, 4) + (12,) * 4,  # A
    (3, 12, 4, 4, 12),        # P
    (6, 6, 12, 4, 4, 12),     # K
    (4, 12, 12, 4, 12, 6, 12),  # G (right heptagon)
    (3, 12, 12) * 2,          # S (opposite acute corners)
    (3, 12, 12, 6, 6, 12, 12),  # W (one acute corner)
))


class FaceCatalogue:
    def __init__(self, excluded):
        self.excluded = excluded
        self._excluded_constant = {w[0] for w in excluded if w == (w[0],) * w[0]}
        by_edge = defaultdict(set)
        neighbors = defaultdict(set)
        for face in FACES:
            if canonical_face(face) in excluded:
                continue
            for i, a in enumerate(face):
                for direction in (-1, 1):
                    rooted = relabel(face, i, direction)
                    b = rooted[1]
                    by_edge[a, b].add(rooted)
                    neighbors[a].add(b)
        self._mixed_by_edge = {edge: tuple(sorted(words)) for edge, words in by_edge.items()}
        self._mixed_neighbors = {a: frozenset(bs) for a, bs in neighbors.items()}

    @cache
    def neighbors(self, a):
        labels = self._mixed_neighbors.get(a, frozenset())
        if a >= 3 and a not in self._excluded_constant:
            return labels | {a}
        return labels

    def admits_edge(self, a, b):
        return b in self.neighbors(a)

    @cache
    def edge_words(self, a, b):
        mixed = self._mixed_by_edge.get((a, b), ())
        if a == b and a >= 3 and a not in self._excluded_constant:
            return tuple(sorted((*mixed, (a,) * a)))
        return mixed

    @cache
    def corner_words(self, a):
        return tuple(sorted(w for b in self.neighbors(a) for w in self.edge_words(a, b)))


@cache
def _catalogue(excluded):
    return FaceCatalogue(excluded)


def get_catalogue(excluded=frozenset()):
    """Return the catalogue omitting these face types in every orientation."""
    return _catalogue(frozenset(canonical_face(tuple(w)) for w in excluded))
