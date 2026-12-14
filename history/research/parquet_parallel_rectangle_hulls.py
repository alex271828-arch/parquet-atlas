"""Recover all eight PP types supported on two parallel rectangular facets.

For aligned rectangles put the lower half-sides at a,b, the upper half-sides
at a+A,b+B, and the translation of the centers at (u,v,h). For A=B=0,
each horizontal component of the translation is zero or half its length in
absolute value. When A is nonzero, a lateral trapezoid forces u=0 and
(v+B)^2+h^2=(v-B)^2+h^2=3A^2. Apply the same rule with the axes exchanged.
If B=0 the other two faces instead force v=0 or |v|=|A|. This leaves
3+2+2 types up to switching the two planes, reversing or exchanging axes.
For distinct edge directions the two planar normal fans alternate, giving a
connected belt of eight equilateral triangles, the square antiprism type.

The hull calculation below takes coordinates only. --compare independently
checks the recovered canonical IDs against the project's two-rectangle census.
"""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import z3

from parquet_decode_host import polygon_kind, project_code, fingerprint
from parquet_host_geometry import _sub, _cross, _dot, _simple, _true, _cos, _verify_points


def rectangle(a, b, u=0, v=0, h=0):
    return [(u+x*a, v+y*b, h) for x, y in ((1,1),(-1,1),(-1,-1),(1,-1))]


def representatives():
    half = z3.Q(1,2)
    for count, (u, v) in enumerate(((0,0),(half,0),(half,half))):
        h = z3.Sqrt(1-u*u-v*v)
        yield f"prism, {count} oblique axes", (
            rectangle(half,half) + rectangle(half,half,u,v,h))
    bottom = rectangle(2,2)
    for v in (0,1):
        yield f"two trapezoids, offset {v}", bottom + rectangle(3,2,0,v,z3.Sqrt(3-v*v))
    for change in (1,-1):
        yield f"four trapezoids, changes (1,{change})", (
            bottom + rectangle(3,2+change,0,0,z3.Sqrt(2)))
    radius = z3.Sqrt(2)/2
    height = z3.Sqrt(radius)
    top = [(radius,0,height),(0,radius,height),(-radius,0,height),(0,-radius,height)]
    yield "square antiprism", rectangle(half,half) + top


def hull(points):
    """Recover maximal supporting planes and order their vertices along hull edges."""
    supports = set()
    for a,b,c in combinations(points,3):
        origin = points[a]
        normal = _cross(_sub(points[b],origin), _sub(points[c],origin))
        heights = [_simple(_dot(normal,_sub(q,origin))) for q in points.values()]
        above = any(_true(h>0) for h in heights)
        below = any(_true(h<0) for h in heights)
        if above != below:
            supports.add(frozenset(v for v,h in zip(points,heights) if _true(h==0)))
    faces = []
    for face in sorted(supports,key=sorted):
        edges = {face & other for other in supports if len(face & other)==2}
        ring = [min(face)]
        while len(ring)<len(face):
            v = ring[-1]
            ring.append(min(w for edge in edges if v in edge for w in edge if w not in ring))
        angles = []
        for i,v in enumerate(ring):
            left = _sub(points[ring[i-1]],points[v])
            right = _sub(points[ring[(i+1)%len(ring)]],points[v])
            dot = _simple(_dot(left,right))
            if _true(dot==0):
                angles.append(90)
            elif _true(4*dot*dot == _dot(left,left)*_dot(right,right)):
                angles.append(60 if _true(dot>0) else 120)
            elif _true(dot<0) and _true(dot*dot == _cos(108)**2*_dot(left,left)*_dot(right,right)):
                angles.append(108)
            else:
                raise ValueError("Unexpected corner angle on a constructed hull")
        polygon_kind(angles)
        faces.append((ring,angles))
    if not _verify_points(faces,points):
        raise ArithmeticError("Exact hull verification failed")
    return faces


def run():
    types = {}
    for name, vertices in representatives():
        points = {v: tuple(map(_simple,p)) for v,p in enumerate(vertices)}
        faces = hull(points)
        uid = fingerprint(project_code(faces))
        inventory = Counter(polygon_kind(angles) for _,angles in faces)
        print(name, dict(sorted(inventory.items())), uid)
        types[uid] = name
    if len(types)!=8:
        raise ArithmeticError("Two of the constructed types coincide")
    return types


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare",type=Path,metavar="JSONL")
    args = parser.parse_args()
    types = run()
    if args.compare:
        with args.compare.open() as source:
            known = {r["id"] for r in map(json.loads,source)
                     if r.get("geometry",{}).get("status")=="realized"}
        if not types.keys() <= known:
            raise ValueError("A recovered type is absent from the comparison file")
        print(f"All {len(types)} recovered types occur among {len(known)} realized types.")
