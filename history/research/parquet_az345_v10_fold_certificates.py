"""Exact independent certificates for three ten-vertex AZ345 exclusions.

Each facet string lists its vertices (0..9) in cyclic order. The angle word
for every quadrilateral is explicit. Triangles are equilateral. Each path
lists successive vertices; its five edges cross four completed stars.

At a four-sided spherical link, the ray pairs on opposite sides of an edge
describe the same diagonal. With a,b and c,d the corner angles flanking the
incoming and outgoing rays, respectively, this gives

    12 cos(delta_out) - 12 cos(delta_in)
       = (4 cos a)(4 cos b) - (4 cos c)(4 cos d).

The factor 12 applies because every corner here is 60 or 120 degrees.
Both dihedral cosines must lie strictly between -1 and 1.
"""
import argparse
from collections import Counter, defaultdict


CASES = {
    '3b658d12': (
        '023 012 041 0364:3636 1952:3636 189 148 253 356 4678:3636 576 597 798',
        (2, 3, 6, 7, 9, 1)),
    '5b43ee93': (
        '0912:3636 049 034 023 152 175 187 198 2563:3636 364 489 4678:3636 576',
        (8, 9, 0, 3, 6, 7)),
    '97fe7ef9': (
        '0129:3636 041 054 0865:3636 098 132 143 279 2367:6363 356 345 687 789',
        (4, 1, 2, 7, 8, 0)),
}


def parse(words):
    faces = []
    for word in words.split():
        ring, _, angles = word.partition(':')
        faces.append((tuple(map(int, ring)), tuple(map(int, angles or '333'))))
    return faces


def check_open_disk(patch):
    edges = Counter()
    vertices = set()
    for ring, _ in patch:
        vertices.update(ring)
        for u, v in zip(ring, ring[1:] + ring[:1]):
            edges[tuple(sorted((u, v)))] += 1
    assert len(vertices) - len(edges) + len(patch) == 1
    boundary = defaultdict(set)
    for (u, v), n in edges.items():
        assert n in (1, 2)
        if n == 1:
            boundary[u].add(v)
            boundary[v].add(u)
    assert boundary and all(len(neighbors) == 2 for neighbors in boundary.values())
    start = next(iter(boundary))
    current = start
    previous = None
    visited = set()
    while current not in visited:
        visited.add(current)
        nxt = next(v for v in boundary[current] if v != previous)
        previous, current = current, nxt
    assert current == start and visited == set(boundary)
    return len(boundary)


def verify(words, walk, verify_id):
    faces = parse(words)
    if verify_id:
        from parquet_c20_collar import code
        assert code(faces).startswith(verify_id)
    internal = set(walk[1:-1])
    patch = [(r,w) for r,w in faces if internal.intersection(r)]
    assert len(faces) == 13 and len(patch) == 10 and check_open_disk(patch) == 5
    cos4 = {3: 2, 6: -2}
    increments = []
    for incoming, center, outgoing in zip(walk, walk[1:], walk[2:]):
        star = {}
        for ring, w in patch:
            if center in ring:
                k = ring.index(center)
                star[ring[k-1]] = ring[(k+1) % len(ring)], cos4[w[k]]
        ray = incoming
        sides = []
        for i in range(4):
            if i == 2:
                assert ray == outgoing
            ray, side = star[ray]
            sides.append(side)
        assert len(star) == 4 and ray == incoming
        increments.append(sides[-1]*sides[0] - sides[1]*sides[2])
    assert sum(increments) == 24
    return increments


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-ids', action='store_true',
                        help='also recompute catalogue IDs (requires the project Python environment)')
    args = parser.parse_args()
    for key, (words, walk) in CASES.items():
        steps = verify(words, walk, key if args.check_ids else None)
        print(f'{key}  path {walk}  12*cos(delta) increments {steps}  total {sum(steps)}')
