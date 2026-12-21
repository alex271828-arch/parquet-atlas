"""Local angular construction for the two mixed-12 cap pairings.

No input files or external libraries.  A chamber record lists ordered pairs
(node, sector label) around that chamber.  The program glues directed sides
and verifies that the prescribed sector labels close at each node.
"""

from collections import Counter
from itertools import product


def sectors(crossed):
    """Three chambers from a quadrant in one end, oriented consistently."""
    for s, i, j in product((1, -1), repeat=3):
        turn = crossed and s < 0
        A, B = (("x", i), ("z", j))[:: (-1 if turn else 1)]
        T = "t", s, A
        U, V = ("u", s, A), ("u", s, B)
        Y = "y", s
        reverse = s * i * j * (-1 if turn else 1) == -1
        for c in (
            ((A, 4), (B, 12), (T, 4)),
            ((T, 4), (B, 6), (V, 3), (U, 3)),
            ((Y, 4), (U, 6), (V, 6)),
        ):
            yield c[::-1] if reverse else c


def darts(crossed):
    """Return (label, node successor, reversed dart) in corner order."""
    directed = {}
    successor = []
    label = []
    for chamber in sectors(crossed):
        b = len(label)
        for i, (p, k) in enumerate(chamber):
            q = chamber[(i + 1) % len(chamber)][0]
            assert (p, q) not in directed
            directed[p, q] = len(label)
            label.append(k)
            successor.append(b + (i + 1) % len(chamber))
    opposite = [directed[q, p] for p, q in directed]
    return tuple((k, successor[opposite[d]], opposite[d]) for d, k in enumerate(label))


def rotations(word):
    for i in range(len(word)):
        yield word[i:] + word[:i]


def words(crossed):
    k, n, o = zip(*darts(crossed))
    todo = set(range(len(k)))
    res = Counter()
    while todo:
        r = min(todo)
        d = r
        w = ()
        while d in todo:
            todo.remove(d)
            w += (k[d],)
            d = n[d]
        assert d == r and sum(360 // j for j in w) == 360
        res[min(min(rotations(w)), min(rotations(w[::-1])))] += 1
    assert len(k) == 80 and sum(res.values()) == 18
    return res


def neighbourhoods(crossed):
    """The three rooted types, up to reflection, generated from a quadrant."""
    k, n, o = zip(*darts(crossed))
    next_chamber = [n[d] for d in o]

    def cycle(f, d):
        yield d
        e = f[d]
        while e != d:
            yield e
            e = f[e]

    def signature(i):
        return tuple(
            tuple(tuple(k[z] for z in cycle(next_chamber, y)) for y in cycle(n, x))
            for x in cycle(next_chamber, i)
        )

    def flip(t):
        return t[:1] + t[:0:-1]

    def key(i):
        p = signature(i)
        q = tuple(tuple(flip(t) for t in flip(a)) for a in p[::-1])
        return min(min(rotations(p)), min(rotations(q)))

    offset = 0
    res = Counter()
    for chamber in sectors(crossed):
        res[key(offset)] += 1
        offset += len(chamber)
    assert list(res.values()) == [8, 8, 8]
    return res
