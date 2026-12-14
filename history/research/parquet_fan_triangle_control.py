"""Blind normal-fan controls for triangular faces: vertices <=5, or all degree four.

Input consists only of this vertex bound and the equilateral face angle. No
target incidence, dihedral table, or polyhedron coordinates are used to grow.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations

TRI = -Q(1, 3)  # spherical cosine rule in the (120,120,120) normal triangle


def other_side(x):
    """Cosine of the next side in a convex equiangular normal quadrilateral."""
    # The four unit edge rays can be written as (u,±v,0), (w,0,±z)
    # in opposite pairs. Adjacent rays make 60 degrees, so uw=1/2.
    # The interior link angles opposite the two diagonals have cosines
    # (8u²−5)/3 and (8w²−5)/3. For their exterior supplements x,y
    # this gives (5−3x)(5−3y)=16.
    return (5 - 16 / (5 - 3 * x)) / 3


def canonical(tiles):
    """Canonical primal triangular faces on the tile indices."""
    face_count = 1 + max(max(t) for t, _ in tiles)
    rings = [tuple(j for j, (tile, _) in enumerate(tiles) if i in tile)
             for i in range(face_count)]
    assert all(len(face) == 3 for face in rings)
    return min(tuple(sorted(tuple(sorted(p[v] for v in f)) for f in rings))
               for p in permutations(range(len(tiles))))


def visit(tiles, directed, normals, results, counts, limit, only_four):
    counts['patches'] += 1
    boundary = [(a, b) for a, b in directed if (b, a) not in directed]
    if not boundary:
        if len(normals) - len(directed) // 2 + len(tiles) == 2:
            assert all(count == 3 for count in normals.values())
            # Three polygons at each normal. Distinct entries and matched sides
            # give one link cycle (each polygon visits a normal at most once).
            code = canonical(tiles)
            assert len(set(code)) == len(code)
            results[code] = Counter(directed.values())
            counts['rooted'] += 1
        return
    if len(tiles) == limit:
        return
    a, b = min(boundary)
    x = directed[(a, b)]
    menus = [(x, other_side(x), x, other_side(x))]
    if not only_four and x == TRI:
        menus.append((x,) * 3)
    for sides in menus:
        # Try old normals as well as fresh ones, in first-appearance order.
        rings = [[b, a]]
        for _ in range(len(sides)-2):
            rings = [ring+[v] for ring in rings
                     for v in range(min(max(max(normals),max(ring))+2,2*limit-4))
                     if v not in ring and normals.get(v, 0)<3]
        for ring in rings:
            counts['attachments'] += 1
            edges = dict(zip(zip(ring, ring[1:]+ring[:1]), sides))
            if any((i,j) in directed or directed.get((j,i),val)!=val
                   for (i,j),val in edges.items()):
                continue
            newdir = directed | edges
            corner_counts = normals + Counter(ring)
            if max(corner_counts.values()) > 3:
                continue
            rim = {i for i,j in newdir if (j,i) not in newdir}
            if any((i in rim) != (n<3) for i,n in corner_counts.items()):
                continue
            visit(tiles+[(ring,sides)],newdir,corner_counts,results,counts,limit,only_four)


def enumerate_control(only_four):
    # With degree four everywhere and faces triangles, 2E=4V=3F, so V=6.
    # Adjacent fold cosines on each primal triangle are related by f=other_side.
    # As f is an involution, x=f^3(x) gives x=f(x), (5−3x)^2=16.
    # Strict convexity allows −1<x<1, so 5−3x must be +4.
    if only_four:
        limit, start, x = 6, list(range(4)), (5-Q(4))/3
        assert other_side(x) == x
    else:
        limit, start, x = 5, list(range(3)), TRI
    directed = dict.fromkeys(zip(start,start[1:]+start[:1]), x)
    results, counts = {}, Counter()
    visit([(start,(x,)*len(start))], directed, Counter(start), results, counts,
          limit, only_four)
    print('All degree four' if only_four else 'At most five vertices',dict(counts))
    for code,sides in sorted(results.items(),key=lambda item:len(item[0])):
        print(len(code), 'faces', code, 'exterior dihedral cosines and multiplicities',
              {str(c):n//2 for c,n in sides.items()})
    return results


if __name__ == '__main__':
    assert sorted(map(len,enumerate_control(False))) == [4,6]
    octa = enumerate_control(True)
    assert list(map(len,octa)) == [8]
    assert list(octa.values()) == [Counter({Q(1,3):24})]
