"""Certify every seven-sided residual corner ring with a trivalent vertex.

Run with the project's Python 3.10 and python-flint. Start at each oriented
trivalent star. At every quadrivalent corner strict convexity selects at
most one outgoing fold. Arb either separates the potential closing angles
or sends them to exact real algebraic comparison. The unit vectors used
in the link computation are edge directions, so no lengths are assumed.
"""

from functools import cache
from itertools import product

from flint import ctx

from parquet_hendecagon_anchored import different_ends_allowed, strict_link
from parquet_mixed_chains import Undecided, quad_step, tri_cos


N = 7
LABELS = (3, 4, 5, 6, 7, 8, 10, 12, 16, 20)
PAIRS = tuple(w for w in product(LABELS, repeat=2) if strict_link((N, *w)))
TRIPLES = tuple(w for w in product(LABELS, repeat=3) if strict_link((N, *w)))


@cache
def transmitted(anchor, path, exact):
    if not path:
        cosine = tri_cos(N, anchor[1], anchor[0], exact)
        return cosine, (1 - cosine**2).sqrt()
    previous = transmitted(anchor, path[:-1], exact)
    return None if previous is None else quad_step(N, path[-1], previous, exact)


def reverse_cancellations(path, word):
    # The path so far has already passed the proper-link tests. Reversing
    # the last convex spherical link gives its incoming fold back exactly.
    if path and path[-1] == word[::-1]:
        return path[:-1]
    return (*path, word)


def canonical(ring):
    opposite = tuple(w[::-1] for w in ring[::-1])
    return min(w[j:] + w[:j] for w in (ring, opposite) for j in range(len(w)))


def anchored_rings():
    assert len(PAIRS) == 30
    assert TRIPLES == ((3, 3, 3), (3, 3, 4), (3, 3, 5), (3, 4, 3),
                       (3, 5, 3), (4, 3, 3), (5, 3, 3))
    # At least four additional faces already exceed the full angle budget.
    assert N * 4 + (N - 2) * 3 > 6 * N
    accepted = set()

    def grow(ring, anchor, reduced_path):
        exact = False
        try:
            fold = transmitted(anchor, reduced_path, False)
        except Undecided:
            exact = True
            fold = transmitted(anchor, reduced_path, True)
        if fold is None:
            return
        for candidate in (PAIRS if len(ring) < N else (ring[0],)):
            if not different_ends_allowed(ring[-1][-1], candidate[0]):
                continue
            if not exact and not fold[0].overlaps(tri_cos(N, *candidate, False)):
                continue
            if transmitted(anchor, reduced_path, True)[0] != tri_cos(N, *candidate, True):
                continue
            if len(ring) == N:
                accepted.add(canonical(ring))
            else:
                grow((*ring, candidate), candidate, ())
        if len(ring) < N:
            for word in TRIPLES:
                if different_ends_allowed(ring[-1][-1], word[0]):
                    grow((*ring, word), anchor, reverse_cancellations(reduced_path, word))

    for anchor in PAIRS:
        grow((anchor,), anchor, ())
    return accepted


if __name__ == '__main__':
    ctx.prec = 160
    rings = anchored_rings()
    assert rings == {((4, 4),) * N, ((5, 5),) * N}
    for ring in sorted(rings):
        print(ring)
    print('Two anchored corner rings up to symmetry.')
