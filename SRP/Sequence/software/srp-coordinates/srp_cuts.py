"""Find physical planar edge-cycle cuts of an embedded, unit-edge star-shaped polyhedron.

A simple planar edge cycle separates the boundary sphere into two patches.
The patches must occupy opposite half-spaces of the plane. The interface is
a disk tiled by unit regular polygons with only rim vertices, with open disk
inside the parent. Each piece must have positive volume, positive intrinsic
curvature at every vertex and a strictly positive visibility-kernel radius.
Coordinate tolerances are in units of the edge length.
"""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import math

import numpy as np
from scipy.optimize import linprog
from shapely.geometry import LineString, Point, Polygon

from cap_tilings import canonical_cycle, cap_tilings
from volumes import oriented_triangles


def _edge(a, b):
    return (a, b) if a < b else (b, a)


@lru_cache(maxsize=512)
def _topology(faces):
    uses = defaultdict(list)
    for i, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1]):
            uses[_edge(a, b)].append(i)
    adjacency = defaultdict(set)
    dual = [[] for _ in faces]
    for edge, incident in uses.items():
        i, j = incident
        a, b = edge
        adjacency[a].add(b)
        adjacency[b].add(a)
        dual[i].append((j, edge))
        dual[j].append((i, edge))

    wedges = np.array(
        [(v, a, b) for v, neighbors in adjacency.items()
         for a, b in combinations(sorted(neighbors), 2)]
    )
    triangles = np.array(oriented_triangles(faces))
    starts = np.cumsum([0] + [len(f) - 2 for f in faces[:-1]])
    orientation = triangles[starts, 3]
    triangles = np.array([t[:3] if t[3] > 0 else t[2::-1] for t in triangles])
    facial = {canonical_cycle(f) for f in faces}
    return np.array(sorted(uses)), dual, wedges, orientation, facial, triangles


def _plane_cycles(neighbors):
    def walk(path, seen):
        for v in neighbors[path[-1]]:
            if v == path[0] and len(path) >= 3 and path[1] < path[-1]:
                yield tuple(path)
            elif v > path[0] and v not in seen:
                yield from walk(path + [v], seen | {v})

    for start in neighbors:
        yield from walk([start], {start})


def _sections(points, edges, wedges, facial, tolerance):
    # Every simple polygon of positive area has a non-collinear corner. Visit
    # planes through all pairs of incident edges, including corners of cycles
    # whose least-labelled vertex happens to be straight.
    v, a, b = wedges.T
    cross = np.cross(points[a] - points[v], points[b] - points[v])
    lengths = np.linalg.norm(cross, axis=1)
    good = lengths > tolerance
    normals = cross[good] / lengths[good, None]
    anchors = points[v[good]]
    axes = points[a[good]] - anchors
    levels = np.einsum("ij,ij->i", normals, anchors)
    heights = normals @ points.T - levels[:, None]
    signs = (heights > tolerance).astype(np.int8) - (heights < -tolerance).astype(np.int8)
    # A cut along existing edges cannot cross the interior of any original edge.
    e, f = edges.T
    possible = np.any(signs > 0, axis=1) & np.any(signs < 0, axis=1)
    possible &= ~np.any(signs[:, e] * signs[:, f] < 0, axis=1)
    seen = set()
    for i in np.flatnonzero(possible):
        on = signs[i] == 0
        key = on.tobytes()
        if key in seen:
            continue
        seen.add(key)
        neighbors = defaultdict(list)
        for u, w in edges[on[e] & on[f]].tolist():
            neighbors[u].append(w)
            neighbors[w].append(u)
        normal = normals[i]
        axis = axes[i]
        axis /= np.linalg.norm(axis)
        basis = np.array((axis, np.cross(normal, axis)))
        projected = points @ basis.T
        for cycle in _plane_cycles(neighbors):
            if cycle in facial:
                continue
            disk = Polygon(projected[list(cycle)])
            if disk.is_valid and disk.area > tolerance:
                yield cycle, normal, levels[i], signs[i], projected, disk


def _patches(dual, cycle):
    rim = {_edge(a, b) for a, b in zip(cycle, cycle[1:] + cycle[:1])}
    remaining = set(range(len(dual)))
    parts = []
    while remaining:
        start = min(remaining)
        remaining.remove(start)
        group = [start]
        for i in group:
            for j, edge in dual[i]:
                if j in remaining and edge not in rim:
                    group.append(j)
                    remaining.remove(j)
        parts.append(sorted(group))
    if len(parts) != 2:
        raise ValueError(
            "Simple edge cycle did not split the oriented boundary sphere into two patches"
        )
    return parts


def _disk_is_clear(faces, signs, projected, disk, cycle, tolerance):
    # The caller has excluded transverse intersections. The section of each
    # original convex face is now empty, a point, an edge or the whole face.
    disk = disk.buffer(-4 * tolerance, join_style="mitre")
    rim = set(cycle)
    rim_edges = {_edge(a, b) for a, b in zip(cycle, cycle[1:] + cycle[:1])}
    for face in faces:
        on = [v for v in face if signs[v] == 0]
        if not on:
            continue
        if len(on) == 1:
            if on[0] in rim:
                continue
            section = Point(projected[on[0]])
        elif len(on) == len(face):
            section = Polygon(projected[on])
        else:
            if len(on) != 2:
                raise ValueError("Uncertain plane contact with a regular face")
            if _edge(*on) in rim_edges:
                continue
            section = LineString(projected[on])
        if disk.intersects(section):
            return False
    return True


def _inside_solid(point, triangles):
    # A clear open disk is connected; an interior point of any tile therefore
    # decides whether the entire open disk is in the interior of the parent.
    a, b, c = np.moveaxis(triangles - point, 1, 0)
    la, lb, lc = (np.linalg.norm(x, axis=1) for x in (a, b, c))

    def dot(u, v):
        return np.einsum("ij,ij->i", u, v)

    denominator = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb
    winding = abs(np.arctan2(dot(a, np.cross(b, c)), denominator).sum()) / (2 * np.pi)
    if min(winding, abs(winding - 1)) > 1e-6:
        raise ArithmeticError(f"Indeterminate winding of the cap interior: {winding}")
    return winding > 0.5


def _face_planes(points, faces, orientation):
    starts = np.array([f[:3] for f in faces])
    a, b, c = np.moveaxis(points[starts], 1, 0)
    normals = np.cross(b - a, c - a)
    normals = normals * (orientation / np.linalg.norm(normals, axis=1))[:, None]
    offsets = np.einsum("ij,ij->i", normals, a)
    areas = np.array([_area(len(f)) for f in faces])
    contributions = offsets * areas / 3
    direction = 1 if contributions.sum() > 0 else -1
    return normals * direction, offsets * direction, contributions * direction


@lru_cache(maxsize=128)
def _area(size):
    return size / (4 * math.tan(math.pi / size))


@lru_cache(maxsize=128)
def _corner_angle(size):
    # Units of π. Compare exact rational angles at the new rim vertices.
    return Fraction(size - 2, size)


def _positive_curvature(cycle, faces, sides, tiling):
    rim = set(cycle)
    cap_angles = dict.fromkeys(cycle, 0)
    for tile in tiling:
        for v in tile:
            cap_angles[v] += _corner_angle(len(tile))
    for side in sides:
        angles = cap_angles.copy()
        for i in side:
            face = faces[i]
            angle = _corner_angle(len(face))
            for v in rim.intersection(face):
                angles[v] += angle
        if any(angle >= 2 for angle in angles.values()):
            return False
    return True


def _kernel_radius(normals, offsets):
    # Maximize the minimum signed distance of a kernel point to the outward
    # supporting planes. A positive optimum is exactly strict visibility.
    coeff = np.column_stack((normals, np.ones(len(normals))))
    result = linprog(
        [0, 0, 0, -1],
        A_ub=coeff,
        b_ub=offsets,
        bounds=(None, None),
        method="highs",
        options={"primal_feasibility_tolerance": 1e-10, "dual_feasibility_tolerance": 1e-10},
    )
    if not result.success:
        raise ArithmeticError("Could not compute the kernel of a capped patch: " + result.message)
    return float(min(offsets - normals @ result.x[:3]))


def enumerate_cuts(shape, record, tolerance=1e-9, *, source_coordinates=False, diagnostics=None):
    """Return labelled cuts, tilings, and the original faces bounding each piece."""
    faces = tuple(tuple(f) for f in shape["faces"])
    data = (
        record["coordinates"]
        if source_coordinates
        else record["exact_coordinate_display"]["numeric_vertices"]
    )
    points = np.asarray(data, dtype=float)
    points = points - points.mean(axis=0)
    edges, dual, wedges, orientation, facial, triangles = _topology(faces)
    surface = points[triangles]
    normals, offsets, contributions = _face_planes(points, faces, orientation)
    if abs(contributions.sum() - record["volume"]) > 5e-8:
        raise ValueError("Oriented surface volume differs from its Atlas value")
    output = []
    sections = _sections(points, edges, wedges, facial, tolerance)
    for cycle, normal, level, signs, projected, disk in sections:
        sides = _patches(dual, cycle)
        patches = [{int(signs[v]) for i in side for v in faces[i]} - {0} for side in sides]
        if patches != [{1}, {-1}] and patches != [{-1}, {1}]:
            continue
        if not _disk_is_clear(faces, signs, projected, disk, cycle, tolerance):
            continue
        tilings = cap_tilings(cycle, projected, disk, tolerance)
        tilings = [tiling for tiling in tilings if _positive_curvature(cycle, faces, sides, tiling)]
        if not tilings or not _inside_solid(points[list(tilings[0][0])].mean(axis=0), surface):
            continue
        radii, volumes = [], []
        for side, occupied in zip(sides, patches):
            cap_sign = -next(iter(occupied))
            cap_volume = cap_sign * level * disk.area / 3
            volume = float(contributions[side].sum() + cap_volume)
            if volume <= tolerance:
                raise ArithmeticError("Degenerate capped component")
            radius = _kernel_radius(
                np.vstack((normals[side], cap_sign * normal)),
                np.append(offsets[side], cap_sign * level),
            )
            if diagnostics is not None:
                diagnostics.append((cycle, radius))
            if radius <= tolerance:
                break
            volumes.append(volume)
            radii.append(radius)
        if len(radii) == 2:
            if abs(sum(volumes) - record["volume"]) > 5e-8:
                raise ArithmeticError("Component volumes do not add to the parent volume")
            output.append(
                {
                    "cycle": list(cycle),
                    "sides": sides,
                    "cap_tilings": [[list(face) for face in tiling] for tiling in tilings],
                    "kernel_clearance": radii,
                    "volumes": volumes,
                }
            )
    return sorted(output, key=lambda c: c["cycle"])
