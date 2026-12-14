"""Dihedral symmetry counts for independent rooted face words on a marked belt."""
from math import prod

from parquet_trivalent_panel_screen import flip_panel
from parquet_trivalent_survey import move_pattern, relabel


def belt_symmetries(face, belt):
    """Return the rotations and reflections preserving both the face and the stars."""
    face = tuple(face)
    belt = tuple(map(tuple, belt))
    if len(face) < 3 or len(face) != len(belt):
        raise ValueError("expected one belt star at each vertex of a polygon")
    return tuple((k, d) for d in (1, -1) for k in range(len(face))
                 if relabel(face, k, d) == face and move_pattern(belt, k, d) == belt)


def _flip_corner(word):
    return word[:1] + word[:0:-1]


def _fixed(domains, offset, direction, reverse):
    # One word determines the choices on a permutation cycle. A reflection
    # fixing a slot additionally requires the word to be its own reversal.
    n = len(domains)
    images = tuple((offset + direction * i) % n for i in range(n))
    visited = set()
    total = 1
    for i, j in enumerate(images):
        domain = domains[i]
        moved = frozenset(reverse(w) for w in domain) if direction == -1 else domain
        if moved != domains[j]:
            raise ValueError("the marked-word domains are not preserved by a belt symmetry")
        if i in visited:
            continue
        if direction == -1 and i == j:
            total *= sum(reverse(w) == w for w in domain)
        else:
            total *= len(domain)
        while i not in visited:
            visited.add(i)
            i = images[i]
    return total


def assignment_counts(edges, corners, group):
    """Count indexed assignments and orbits before coupling lengths or links.

    Edge slot i runs from vertex i to i+1. A corner word starts at its marked
    vertex. An absent corner has the singleton domain containing the empty word.
    """
    edges = tuple(frozenset(map(tuple, domain)) for domain in edges)
    corners = tuple(frozenset(map(tuple, domain)) for domain in corners)
    group = tuple(group)
    if len(edges) < 3 or len(edges) != len(corners) or (0, 1) not in group:
        raise ValueError("expected a polygon's edge and corner domains and its stabilizer")
    indexed = prod(map(len, edges)) * prod(map(len, corners))
    fixed_sum = 0
    for k, d in group:
        # A reversal maps the edge starting at i to the one ending at k-i.
        fixed_edges = _fixed(edges, k - (d == -1), d, flip_panel)
        fixed_sum += fixed_edges * _fixed(corners, k, d, _flip_corner)
    orbits, remainder = divmod(fixed_sum, len(group))
    if remainder:
        raise ValueError("the supplied symmetries do not yield an integral orbit count")
    return {"indexed": indexed, "up_to_symmetry": orbits}
