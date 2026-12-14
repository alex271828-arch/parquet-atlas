"""Recover a closed model by developing a unit-edge specialization of a rim.

Restore the seed to its equilateral triangle and each pair of sectors
(6,4),(4,6) to (3,8),(8,3) before development. All three octagons then
share a unit edge with the seed. At each remaining rim sector use the
regular polygon of that angle. The point hull is a proposed continuation;
its facets and their angles must pass exact verification. A failed unit
specialization is never used to exclude a rim.
"""
from functools import cache
from itertools import pairwise

import numpy as np
from scipy.spatial import ConvexHull

from parquet_decagon_333_closures import verified_code
from parquet_f_cap_witnesses import sub
from parquet_hp_outer import ball
from parquet_layer_links import cross, dot
from parquet_mixed_chains import REAL, trig
from parquet_rim8_frames import edge_directions, face_frames, vector_id


BEVEL = ((6, 4), (4, 6))
UNBEVELED = ((3, 8), (8, 3))


def restore_arcs(arcs):
    paths = []
    for path in arcs:
        blocks = (path[:2], path[2:])
        paths.append(sum((UNBEVELED if block == BEVEL else block for block in blocks), ()))
    return tuple(paths)


def regular_polygon(start, frame, size):
    vertices = [start]
    for direction in edge_directions(frame, (size,)*size):
        vertices.append(tuple(a+b for a,b in zip(vertices[-1], direction)))
    assert vertices.pop() == start
    return tuple(vertices)


def unit_collar(restored):
    """Build all regular facets incident to the twelve free rim vertices."""
    frames = face_frames(restored)
    seed = regular_polygon((REAL(0),)*3, frames[0], 3)
    # The three side panels traverse the seed edges in reverse. Their base
    # edges start at seed corners 0, 2, 1 in the restored triangle.
    panels = [regular_polygon(seed[start], frames[panel+1], 8)
              for panel,start in zip((0, 2, 4), (0, 2, 1))]
    polygons = [seed, *panels]
    states = sum(restored, ())
    free = [panels[j//4][6-j%4] for j in range(12)]
    for j, state in enumerate(states):
        # A unit specialization requires both corners of the neighbor to
        # prescribe the same regular polygon. This holds after restoring D.
        label = state[-1]
        assert label == states[(j+1)%12][0]
        polygons.append(regular_polygon(free[j], frames[6+j], label))
    corner_frames = iter(frames[18:])
    for v,state in zip(free,states):
        if len(state) == 3:
            polygons.append(regular_polygon(v, next(corner_frames), state[1]))
    assert next(corner_frames, None) is None
    return polygons


def index_polygons(polygons):
    point_ids, points, faces = {}, [], {}
    for polygon in polygons:
        ring = []
        for p in polygon:
            key = vector_id(p)
            if key not in point_ids:
                point_ids[key] = len(points)
                points.append(p)
            ring.append(point_ids[key])
        vertices = frozenset(ring)
        assert len(vertices) == len(ring)
        if vertices not in faces:
            faces[vertices] = ring
    return points,faces


def regular_cycle(face, points):
    """Reconstruct a unit polygon from its set of coplanar extreme points."""
    neighbors = {}
    for i in face:
        neighbors[i] = sorted(j for j in face if j != i
                              and dot(sub(points[i], points[j]), sub(points[i], points[j])) == 1)
    if any(len(adj) != 2 for adj in neighbors.values()):
        raise ValueError("Proposed supporting facet is not a regular unit polygon")
    start = min(face)
    ring = [start, neighbors[start][0]]
    while True:
        nxt, = (k for k in neighbors[ring[-1]] if k != ring[-2])
        if nxt == start:
            break
        if nxt in ring:
            raise ValueError("Unit sides do not form a simple cycle")
        ring.append(nxt)
    if frozenset(ring) != face:
        raise ValueError("Disconnected unit sides on a proposed supporting facet")
    return ring


@cache
def developed_parent(restored):
    points,visible = index_polygons(unit_collar(restored))
    numeric = np.array([[float(ball(x)) for x in p] for p in points])
    # Triangulation only proposes supporting planes. Recover the complete
    # coplanar vertex sets exactly, then verify maximal facets, edge pairing
    # and actual corner angles over the real algebraic field.
    supports = set()
    for triangle in ConvexHull(numeric).simplices:
        a,b,c = [points[i] for i in triangle]
        normal = cross(sub(b,a), sub(c,a))
        heights = [dot(normal, sub(p,a)) for p in points]
        if not all(not REAL.lt(h,0) for h in heights) and not all(not REAL.gt(h,0) for h in heights):
            raise ValueError("Proposed hull plane crosses the developed collar")
        supports.add(frozenset(i for i,h in enumerate(heights) if h == 0))
    if not visible.keys() <= supports:
        raise ValueError("A prescribed entire polygon is absent from the point hull")
    rings = list(visible.values())
    for face in sorted(supports - visible.keys(), key=sorted):
        rings.append(regular_cycle(face, points))
    faces = [(ring,(len(ring),)*len(ring)) for ring in rings]
    for ring,_ in faces:
        for i,j in pairwise(ring+[ring[0]]):
            d = sub(points[i], points[j])
            assert dot(d,d) == 1
    assert set(range(len(points))) == set().union(*(set(ring) for ring,_ in faces))
    angles = {120//len(ring): (-trig(len(ring), True)[0], trig(len(ring), True)[1])
              for ring,_ in faces}
    verified_code(points, faces, angles)
    return points,faces


def parent_from_rim(arcs):
    """Return exact vertices and (vertex cycle, angle word) facets; seed is face 0."""
    return developed_parent(restore_arcs(arcs))
