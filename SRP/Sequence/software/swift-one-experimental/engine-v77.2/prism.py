"""Exact labeled poses of prisms with optional square pyramids on the sides.

Only the cyclic face lists are used. See ../prism.md for the coverage proof.
The caller must still check embedding and the closed visibility kernel.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product


def _cycle(face):
    """Canonicalize an undirected simple cycle, preserving its adjacency."""
    k = face.index(min(face))
    ring = face[k:] + face[:k]
    return min(ring, ring[:1] + ring[:0:-1])


def _match(faces):
    cycles = set()
    by_size = defaultdict(list)
    neighbors = defaultdict(set)
    for face in faces:
        face = tuple(face)
        if (len(face) < 3 or any(type(v) is not int for v in face)
                or len(set(face)) != len(face)):
            return None
        key = _cycle(face)
        if key in cycles:
            return None
        cycles.add(key)
        by_size[len(face)].append(key)
        for u, v in zip(face, face[1:] + face[:1]):
            neighbors[u].add(v)
            neighbors[v].add(u)

    for n in sorted(by_size, reverse=True):
        # Each replaced side adds one label and three faces to the prism.
        count = len(neighbors) - 2*n
        if not 0 <= count <= n-2 or len(cycles) != n+2+3*count:
            continue
        for bottom, cap in combinations(sorted(by_size[n]), 2):
            if not set(bottom).isdisjoint(cap):
                continue
            matches = [neighbors[v].intersection(cap) for v in bottom]
            if any(len(row) != 1 for row in matches):
                continue
            top = tuple(next(iter(row)) for row in matches)
            if len(set(top)) != n or _cycle(top) != cap:
                continue
            tips = neighbors.keys() - set(bottom) - set(top)
            by_rim = {frozenset(neighbors[v]):v for v in tips}
            if len(by_rim) != count:
                continue
            expected = {bottom, cap}
            intact = []
            pyramids = []
            for i in range(n):
                j = (i+1) % n
                rim = (bottom[i], bottom[j], top[j], top[i])
                square = _cycle(rim)
                if square in cycles:
                    expected.add(square)
                    intact.append(i)
                else:
                    tip = by_rim.get(frozenset(rim))
                    if tip is None:
                        break
                    pyramids.append((i, tip))
                    for u, v in zip(rim, rim[1:] + rim[:1]):
                        expected.add(_cycle((u, v, tip)))
            else:
                if (expected == cycles and len(pyramids) == count and
                        any(2*(j-i) % n for i, j in combinations(intact, 2))):
                    return bottom, top, pyramids
    return None


@lru_cache(maxsize=32)
def _rings(n):
    from runtime import A
    from algebraic import cosine, sine
    half = A(1)/2
    radius = half/sine(1, n)
    points = []
    for i in range(n):
        x = radius*sine(2*i-1, n)
        y = radius*cosine(2*i-1, n)
        points.append(((x, y, -half), (x, y, half)))
    return points, radius*cosine(1, n)


@lru_cache(maxsize=128)
def _apices(n, i):
    from runtime import A
    from algebraic import cosine, sine
    _, apothem = _rings(n)
    height = A(2).sqrt()/2
    x, y = sine(2*i, n), cosine(2*i, n)
    return tuple((r*x, r*y, A(0)) for r in (apothem+height, apothem-height))


def poses(faces):
    """Return all sign choices modulo global reflection, or None if unsupported."""
    match = _match(faces)
    if match is None:
        return None
    bottom, top, pyramids = match
    n = len(bottom)
    # Center both rings and put one pyramid on a coordinate axis when possible.
    origin = pyramids[0][0] if pyramids else 0
    rings, _ = _rings(n)
    base = {}
    for i, (u, v) in enumerate(zip(bottom, top)):
        base[u], base[v] = rings[(i-origin) % n]
    tips = [v for i, v in pyramids]
    options = [_apices(n, (i-origin) % n) for i, v in pyramids]
    return [{**base, **dict(zip(tips, choice))} for choice in product(*options)]
