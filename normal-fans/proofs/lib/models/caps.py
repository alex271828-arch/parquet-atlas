"""Thirteen finite cases of Enumerating maximal parquet fans on the sphere.

Generate oriented darts and rooted local patterns using only integer labels.
No catalogue, prebuilt patterns, geometry files or external packages are used.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
F = (5, 30, 6, 6, 30, 30, 6, 6, 30)


def pairs(w):
    return zip(w, w[1:] + w[:1])


def cap(m, y):
    """Triangular polar rings. Each pair is (node, denominator of angle)."""
    k = m // 2
    u, s = ("U", m), ("S", k if y == 4 else 5)

    def belt(i, lower=False):
        if i % 2:
            return f"Y{i % k}", y
        return f"X{i % k}", 6 if lower else 3

    for i in range(k):
        a, b, r = f"Q{i}", f"Q{(i + 1) % k}", (f"R{i}", 3)
        yield u, (a, 6), r
        yield u, r, (b, 6)
        yield (a, 3), r, (b, 3), belt(i + 1), belt(i)
        if y == 4:
            yield s, belt(i, True), belt(i + 1, True)
        elif i % 2 == 0:
            v, w = (f"V{i}", 6), (f"V{(i + 2) % k}", 6)
            yield belt(i, True), belt(i + 1), v
            yield belt(i + 2, True), belt(i + 1), w
            yield belt(i + 1), v, w
            yield s, v, w


def bases(m):
    """Octahedral and icosahedral graphs, with their independent sets."""
    if m == 8:
        p = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        p += [tuple(-x for x in v) for v in p]
    else:
        # Encode phi by 2. The sign of a dot product is unchanged since it
        # involves either one term or a sum of the form ±1 ± phi².
        p = [
            v[-i:] + v[:-i]
            for i in range(3)
            for a, b in product((1, -1), repeat=2)
            for v in [(0, a, 2 * b)]
        ]

    def dot(i, j):
        return sum(a * b for a, b in zip(p[i], p[j]))

    v = range(len(p))
    edges = {(i, j) for i, j in combinations(v, 2) if dot(i, j) >= 0}
    assert set(Counter(i for e in edges for i in e).values()) == {m // 2}
    tris = [
        t for t in combinations(v, 3) if all(e in edges for e in combinations(t, 2))
    ]
    # By the independent-set lemma, size and presence of an antipodal pair
    # specify the orbit. No graph isomorphism package is needed.
    reps = {}
    for size in range(5):
        for t in combinations(v, size):
            if any(e in edges for e in combinations(t, 2)):
                continue
            opposite = any(dot(i, j) == -dot(i, i) for i, j in combinations(t, 2))
            reps.setdefault((size, opposite), t)
    assert len(reps) == (3 if m == 8 else 5)
    return tris, reps.values()


def mirrors(m, triangles, chosen):
    """Keep the two mirror triangles or change them to WRY and MXRY."""
    for t in triangles:
        x = "X" + "-".join(map(str, t))
        for i, j in combinations(t, 2):
            if i not in chosen and j not in chosen:
                l = (f"L{i}-{j}", 4)
                for a in (i, j):
                    yield (f"M{a}", m), l, (x, 6)
            else:
                a, b = (i, j) if i in chosen else (j, i)
                assert b not in chosen
                r, y = (f"R{a}-{x}", 4), f"Y{a}-{b}"
                yield (f"M{a}", m), r, (y, 6)
                yield (f"M{b}", m), (x, 3), r, (y, 3)


def roofs():
    """A prism with each rectangle between consecutive 6's capped."""
    for i, label in enumerate(F):
        j = (i - 1) % len(F)
        for pole in "US":
            u = pole, label
            if label != 6:
                yield u, (f"E{j}", 4), (f"E{i}", 4)
                continue
            a, b = (i, j) if F[i + 1] == 6 else (j, i)
            x, y = f"E{a}{pole}", f"E{a}E{b}"
            yield u, (x, 3), (y, 3), (f"E{b}", 4)
            yield (f"E{a}", 4), (x, 6), (y, 6)


def models():
    for m, y in ((12, 4), (16, 4), (20, 4), (20, 5)):
        yield f"U{m}-{y}", cap(m, y)
    for m, name in ((8, "B3"), (10, "H3")):
        triangles, choices = bases(m)
        for t in choices:
            suffix = "-" + "".join(map(str, t)) if t else ""
            yield name + suffix, mirrors(m, triangles, t)
    yield "F", roofs()


def darts(chambers):
    """Orient adjacent tiles oppositely on each wall. Recover n = s o."""
    tiles = list(chambers)
    incidences = defaultdict(list)
    area = 0
    for i, tile in enumerate(tiles):
        assert len({v for v, _ in tile}) == len(tile)
        excess = sum(Fraction(2, k) for _, k in tile) - (len(tile) - 2)
        assert excess > 0
        area += excess
        for (v, _), (w, _) in pairs(tile):
            incidences[tuple(sorted((v, w)))].append((i, v < w))
    assert area == 4
    graph = defaultdict(list)
    for (a, x), (b, y) in incidences.values():
        assert a != b
        graph[a].append((b, x == y))
        graph[b].append((a, x == y))
    reverse, queue = {0: False}, [0]
    for a in queue:
        for b, flip in graph[a]:
            sign = reverse[a] ^ flip
            if b not in reverse:
                reverse[b] = sign
                queue.append(b)
            assert reverse[b] == sign
    assert len(reverse) == len(tiles)
    indices, labels, successors = {}, [], []
    for i, tile in enumerate(tiles):
        if reverse[i]:
            tile = tile[::-1]
        first = len(labels)
        for (v, k), (w, _) in pairs(tile):
            assert (v, w) not in indices
            indices[v, w] = len(labels)
            labels.append(k)
            successors.append(len(labels))
        successors[-1] = first
    opp = [indices[w, v] for v, w in indices]
    return [(k, successors[o], o) for k, o in zip(labels, opp)]


def rotations(w):
    return [w[i:] + w[:i] for i in range(len(w))]


def rooted(perm, value):
    """List values on each cycle starting at each of its darts."""
    result = {}
    for d in range(len(perm)):
        if d in result:
            continue
        cycle, i = [], d
        while i not in cycle:
            cycle.append(i)
            i = perm[i]
        assert i == d
        result.update(zip(cycle, rotations(tuple(value[i] for i in cycle))))
    return result


def mirror(p):
    def flip(t):
        return t[:1] + t[:0:-1]

    return min(rotations(tuple(tuple(flip(w) for w in flip(n)) for n in p[::-1])))


def patterns(rows):
    k, n, o = zip(*rows)
    s = [n[i] for i in o]
    words = rooted(s, k)
    stars = rooted(n, words)
    assert (
        sum(Fraction(1, len(v)) for v in stars.values())
        + sum(Fraction(1, len(v)) for v in words.values())
        == 2 + len(k) // 2
    )
    for star in set(stars.values()):
        w = tuple(c[0] for c in star)
        assert sum(Fraction(1, i) for i in w) == 1
        assert len(set(w)) == 1 or any(
            w in rotations(t) or w[::-1] in rotations(t)
            for t in (
                (3, 3, 6, 6),
                (3, 6) * 2,
                (3, 6, 6, 6, 6),
                (6, 6, 12, 12) * 2,
                (6, 6, 12, 4, 4, 12),
                F,
            )
        )
    return {min(rotations(p)) for p in rooted(s, stars).values()}
