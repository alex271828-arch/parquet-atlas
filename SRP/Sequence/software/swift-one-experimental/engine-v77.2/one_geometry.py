"""Pointwise decisions and proper-motion orbits of exact one-parameter poses.

Coverage of the parameter domain is the caller's responsibility. In
particular, an admissible sample of a sign-invariant open arc is evidence
of a family and must not be inserted into the bank of isolated poses.
"""
from copy import deepcopy
from itertools import combinations

from flint import ctx

import runtime
from classifier_dispatch import _body
from geometry_witness import _support, _radial, coordinate_boxes
from proper_orbits import orientation
from trivalent_metric import A, cross, dot, sub


def _feasible(rows, dimension):
    """Find x with row[:-1] . x + row[-1] >= 0, or return None.

    When a new constraint cuts off the current point, any solution gives
    a segment from that point crossing the new boundary within the earlier
    constraints. Eliminate one coordinate on that boundary. This decreases
    the dimension even when the feasible set has empty interior.
    """
    point = (A(),) * dimension
    for i, row in enumerate(rows):
        if (dot(row[:-1], point) + row[-1]).sign() >= 0:
            continue
        j = next((j for j, a in enumerate(row[:-1]) if a), None)
        if j is None:
            return None
        formula = tuple(-a / row[j] for k, a in enumerate(row) if k != j)
        restricted = []
        for prev in rows[:i]:
            rest = prev[:j] + prev[j+1:]
            restricted.append(tuple(a + prev[j]*b for a, b in zip(rest, formula)))
        q = _feasible(restricted, dimension - 1)
        if q is None:
            return None
        value = dot(formula[:-1], q) + formula[-1]
        point = q[:j] + (value,) + q[j:]
    return point


def _separated(f, g, points):
    """Exact version of geometry_linear's strict face-pair separator.

    For disjoint faces use an affine separator. At a common vertex it
    passes through the vertex. At a common edge it contains the edge.
    In the latter two cases this separates the local cones after taking
    the quotient by their prescribed common flat. An overlap of the
    cones would already give extra contact near the vertex or edge
    midpoint. Strict homogeneous inequalities can be scaled to >= 1.
    """
    shared = sorted(set(f) & set(g))
    if len(shared) > 2:
        return False
    if len(shared) == 2:
        a, b = shared
        if any((h.index(a) - h.index(b)) % len(h) not in (1, len(h)-1)
               for h in (f, g)):
            return False
        axis = sub(points[b], points[a])

    def side(v):
        if not shared:
            return (*points[v], A(1))
        ray = sub(points[v], points[shared[0]])
        return cross(ray, axis) if len(shared) == 2 else ray

    rows = [(*side(v), A(-1)) for v in f if v not in shared]
    rows.extend((*(-x for x in side(v)), A(-1)) for v in g if v not in shared)
    return _feasible(rows, 3 if shared else 4) is not None


def _exact_geometry(faces, points):
    """Decide embedding, then the closed kernel, with exact qqbar signs."""
    for f, g in combinations(faces, 2):
        if not _separated(f, g, points):
            return False
    rows = []
    for face in faces:
        a, b, c = (points[v] for v in face[:3])
        normal = cross(sub(b, a), sub(c, a))
        rows.append((*normal, -dot(normal, a)))
    # Test both orientations of the embedded sphere. The exterior
    # halfspaces cannot have a common point p, since the sum of outward
    # area vectors dotted with (face point - p) equals three times volume.
    return (_feasible(rows, 3) is not None or
            _feasible([tuple(-x for x in row) for row in rows], 3) is not None)


def _strict_certificate(faces, points):
    """Swift's two sufficient certificates. A miss goes to exact geometry."""
    with ctx.workprec(160):
        boxes = coordinate_boxes(points)
        if boxes is not None:
            return _support(faces, boxes) or _radial(faces, boxes)
    return None


def _interior_labels(points):
    """Count only labels strictly inside the convex hull.

    A boundary point admits a supporting normal. Scale a nonzero component
    to +1 or -1, leaving just two free coordinates in each feasibility test.
    This also handles labels inside a planar hull facet or along a hull edge.
    """
    def on_boundary(v):
        rays = [sub(points[v], points[w]) for w in points if w != v]
        for j in range(3):
            for sign in (1, -1):
                rows = [r[:j] + r[j+1:] + (sign*r[j],) for r in rays]
                if _feasible(rows, 2) is not None:
                    return True
        return False

    return [v for v in sorted(points) if not on_boundary(v)]


def _actions(faces, n):
    """Swift's permutation action on the full triangular distance table."""
    pairs = list(combinations(range(n), 2))
    slot = {e: i for i, e in enumerate(pairs)}
    for p in runtime.automorphisms(faces):
        parity = orientation(faces, [[p[i] for i in f] for f in faces])
        yield tuple(slot[tuple(sorted((p[i], p[j])))] for i, j in pairs), parity


class Bank:
    def __init__(self, faces):
        labels, self.faces = runtime.normalize([list(f) for f in faces])
        if labels != list(range(len(labels))):
            raise ValueError("expected consecutive labels starting at zero")
        self.labels = labels
        self.requirements = runtime.requirements(self.faces)
        self._actions = None
        self._seen = set()
        self._poses = []

    def _geometry(self, points):
        if set(points) != set(self.labels) or any(len(p) != 3 for p in points.values()):
            raise ValueError("expected a complete three-dimensional placement")
        if runtime.check(points, self.requirements) is not None:
            return None
        verified = _strict_certificate(self.faces, points)
        if verified is not None:
            return verified
        if _exact_geometry(self.faces, points):
            return dict(method="exact face separation and closed halfspaces",
                        proper_embedding=True, kernel_kind="closed_feasible")
        return None

    def accepts(self, points):
        """Test a pose without changing the isolated realization list."""
        return self._geometry(points) is not None

    def add(self, points):
        """Return admissibility, including True for a previously seen orbit."""
        geometry = self._geometry(points)
        if geometry is None:
            return False
        body = _body(points, geometry)
        # All entries use a single canonical qqbar polynomial-root encoding.
        key = tuple(body["squared_distances_exact"])
        if key in self._seen:
            return True
        if self._actions is None:
            self._actions = list(_actions(self.faces, len(self.labels)))
        # Unlike runtime.publish, this also accepts a single representative
        # per orbit. Generate its labeled images instead of requiring a bank
        # already closed under all relabelings. An orientation-reversing
        # metric stabilizer identifies the two mirror images exactly.
        images = set()
        chiral = True
        for action, parity in self._actions:
            image = tuple(key[j] for j in action)
            images.add(image)
            if image == key and parity < 0:
                chiral = False
        if key not in images:
            raise ArithmeticError("missing identity automorphism")
        interior = [] if geometry.get("all_vertices_exposed") else _interior_labels(points)
        for reflected in range(1 + chiral):
            coords = body["coordinates_exact"]
            if reflected:
                coords = [[(-points[v][0]).text(), *row[1:]]
                          for v, row in zip(self.labels, coords)]
            self._poses.append(dict(
                id=len(self._poses) + 1, vertex_order=self.labels,
                coordinates_exact=coords, reflected=bool(reflected), chiral=chiral,
                interior_vertices=len(interior), interior_labels=interior,
                proper_embedding=True, kernel_nonempty=True,
                geometry_proof=geometry["method"]))
        self._seen.update(images)
        return True

    def result(self):
        """Return a snapshot. Stable sorting leaves IDs and equal counts intact."""
        poses = sorted(self._poses, key=lambda p: p["interior_vertices"])
        return dict(equivalence=runtime.EQUIVALENCE, proper_count=len(poses),
                    realizations=deepcopy(poses))
