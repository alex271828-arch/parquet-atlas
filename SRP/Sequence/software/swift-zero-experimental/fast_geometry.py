"""Embedding and closed visibility for a checked, coherently wound metric sphere."""
from itertools import combinations

from flint import ctx

import runtime
from interval_pruning import boxes, add, sub, scale, dot, cross
from one_geometry import _feasible, _separated
from trivalent_metric import cross as exact_cross, dot as exact_dot


def _one_side(distances, face):
    # Own vertices are omitted because their plane values are exactly zero.
    values = [distances[v] for v in face if v in distances]
    return all(d > 0 for d in values) or all(d < 0 for d in values)


def _edges_clear(f, g, normal, distances, box):
    """Test g's boundary against f. None leaves an uncertain contact."""
    if any(distances[v].contains(0) for v in g if v in distances):
        return None
    for u, v in zip(g, g[1:]+g[:1]):
        if u not in distances or v not in distances:
            continue  # The only intersection here is the shared endpoint.
        a, b = distances[u], distances[v]
        if (a > 0) == (b > 0):
            continue
        q = add(box[u], scale(sub(box[v], box[u]), a/(a-b)))
        margins = [dot(normal, cross(sub(box[y], box[x]), sub(q, box[x])))
                   for x, y in zip(f, f[1:]+f[:1])]
        if all(d > 0 for d in margins):
            return False
        if not any(d < 0 for d in margins):
            return None
    return True


def _embedding(faces, points, box, normals, sides):
    pending = []
    for i, j in combinations(range(len(faces)), 2):
        f, g = faces[i], faces[j]
        shared = set(f).intersection(g)
        if len(shared) > 2:
            return False
        if len(shared) == 2:
            a, b = shared
            if any((h.index(a)-h.index(b)) % len(h) not in (1, len(h)-1)
                   for h in (f, g)):
                return False
            # Distinct planes meet only along the edge. Coplanar faces
            # occupy opposite sides iff their coherent normals agree.
            if dot(normals[i], normals[j]) > 0:
                continue
        if _one_side(sides[i], g) or _one_side(sides[j], f):
            continue
        if len(shared) < 2:
            # For distinct planes the intersection is a point or segment.
            # Each endpoint lies on at least one polygon boundary.
            left = _edges_clear(f, g, normals[i], sides[i], box)
            right = _edges_clear(g, f, normals[j], sides[j], box)
            if left is False or right is False:
                return False
            if left and right:
                continue
        pending.append((f, g))
    return all(_separated(f, g, points) for f, g in pending)


def _kernel(faces, points, box, sides):
    # Six times oriented volume. If uncertain, retain both orientations.
    volume = sum(dot(box[f[0]], cross(box[u], box[v]))
                 for f in faces for u, v in zip(f[1:], f[2:]))
    signs = (1,) if volume > 0 else (-1,) if volume < 0 else (1, -1)
    for sign in signs:
        # First try the barycenter and the vertices. A vertex lies exactly
        # on its incident planes, including any flat seams.
        if all(sign*sum(row.values()) < 0 for row in sides):
            return True
        if any(all(v not in row or sign*row[v] < 0 for row in sides) for v in box):
            return True

    rows = []
    for f in faces:
        a, b, c = (points[v] for v in f[:3])
        n = exact_cross(sub(b, a), sub(c, a))
        rows.append((*n, -exact_dot(n, a)))
    # At an embedding the exterior halfspaces cannot all meet, by the
    # divergence theorem. Boundary points of the inward kernel are allowed.
    return any(_feasible([tuple(-sign*x for x in row) for row in rows], 3)
               is not None for sign in signs)


def accepts(faces, points):
    """Caller has verified every face chord, vertex distinctness and topology."""
    with ctx.workprec(160):
        box = boxes(points)
        normals, sides = [], []
        for f in faces:
            a, b, c = (box[v] for v in f[:3])
            n = cross(sub(b, a), sub(c, a))
            normals.append(n)
            sides.append({v: dot(n, sub(q, a)) for v, q in box.items() if v not in f})
        return (_embedding(faces, points, box, normals, sides)
                and _kernel(faces, points, box, sides))
