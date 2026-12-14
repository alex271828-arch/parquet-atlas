"""Exact planar dissections of the two horizontal faces in three (3,3,3) layers.

Vertices use the integral power basis 1,z,z^2,z^3, z=exp(i*pi/6).
Each T or S places an oriented unit equilateral triangle or square.
Equality of the sum of their boundaries to the convex polygon boundary
proves the dissection by winding number, including interior disjointness.
"""

from collections import defaultdict


GROWING_BASE = (2, 1, 1, 1, 2, 0)
# Shrinking wall widths at the upper rim, bottom tiling, and top tiling.
# The alternating growing walls gain one and the shrinking walls lose one.
CERTIFICATES = (
    ((1, 1, 1, 1, 1, 1),
     "TTTTSSTTTSTTTSTTTSSTTTSSTSTSSTSTTTTTTTTTSTTTS",
     "TSSSTSSTSTSSTSSSTSSTTTTTTTTTTTTTTTTTTTTTTTTTTT"),
    ((0, 1, 0, 0, 1, 0),
     "TTSSTSTSTTTSTSTSTTTTTSTTTS",
     "TTTTTTTSTTTTTTSTTTTTTTSSTTTTTTT"),
    ((0, 0, 0, 0, 0, 0),
     "TTSSTSTSTSTSTSTTTTTT",
     "TTTTTTTTTTTTTTTTTTTTTTTTTTT"),
)

HALF_DIRECTIONS = ((1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1),
                   (-1,0,1,0), (0,-1,0,1))
DIRECTIONS = HALF_DIRECTIONS + tuple(tuple(-s for s in u) for u in HALF_DIRECTIONS)
ORIGIN = (0,0,0,0)


def walk(p, k):
    return tuple(a + b for a, b in zip(p, DIRECTIONS[k]))


def verify_tiling(lengths, certificate):
    boundary = set()
    tiles = []
    p = ORIGIN
    for direction, length in enumerate(lengths):
        for _ in range(length):
            boundary.add((p, direction))
            p = walk(p, direction)
    assert p == ORIGIN
    for tile in certificate:
        outgoing = defaultdict(list)
        for p, k in boundary:
            outgoing[p].append(k)
        # The replay starts each tile at the least-angle convex corner,
        # breaking ties by the vertex coordinates and outgoing direction.
        corners = []
        for p, incoming in boundary:
            q = walk(p, incoming)
            reverse = (incoming + 6) % 12
            angle, leaving = min(((reverse - k) % 12, k) for k in outgoing[q])
            if angle < 6:
                corners.append((angle, q, leaving))
        _, anchor, direction = min(corners)
        n = {"T":3, "S":4}[tile]
        tiles.append((anchor, direction, n))
        p = anchor
        for j in range(n):
            k = (direction + j*(12//n)) % 12
            q = walk(p, k)
            if (p, k) in boundary:
                boundary.remove((p, k))
            else:
                backwards = (q, (k+6) % 12)
                assert backwards not in boundary
                boundary.add(backwards)
            p = q
        assert p == anchor
    assert not boundary
    return tiles


def interleave(a, b):
    return tuple(length for pair in zip(a,b) for length in pair)


def verify():
    witnesses = []
    for shrinking_rim, lower, upper in CERTIFICATES:
        bottom = interleave(tuple(a+1 for a in shrinking_rim), GROWING_BASE)
        top = interleave(shrinking_rim, tuple(b+1 for b in GROWING_BASE))
        verify_tiling(bottom, lower)
        verify_tiling(top, upper)
        witnesses.append({
            "panels": "".join("Z" if a else "T" for a in shrinking_rim),
            "lower_direction_lengths": bottom,
            "upper_direction_lengths": top,
            "spoke_length": 1,
            "lower_tiles": {"triangles":lower.count("T"), "squares":lower.count("S")},
            "upper_tiles": {"triangles":upper.count("T"), "squares":upper.count("S")},
        })
    return witnesses


if __name__ == "__main__":
    import json
    print(json.dumps(verify(), indent=2))
