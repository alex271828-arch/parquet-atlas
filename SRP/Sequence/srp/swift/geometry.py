"""Exact geometric admissibility and unlabelled proper-isometry orbits."""

from functools import lru_cache
from itertools import combinations

from flint import arb, ctx

from srp.exact.algebraic import (
    A,
    add,
    arb_of,
    bind,
    chord,
    cosine,
    cross,
    det,
    dot,
    norm,
    ptr,
    scale,
    sine,
    sub,
    ulong,
)

from .hinges import Unresolved


@lru_cache(None)
def polygon(n):
    x = y = A(0)
    result = []
    for i in range(n):
        result.append((x, y, A(0)))
        x, y = x + cosine(2 * i, n), y + sine(2 * i, n)
    return result


def _ball_sign(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def _vector_normal(points, i, j, k):
    return cross(sub(points[j], points[i]), sub(points[k], points[i]))


def radial(faces, links, balls, center=None):
    """Quick rigorous embedding proof for strict star centers.

    The default center is the vertex barycenter. A common strict sign makes
    radial projection locally one-to-one on face and edge interiors. At each
    vertex the projected tangent rays advance in steps strictly between 0 and
    pi. They must wind once. The resulting local homeomorphism onto the sphere
    is a one-sheeted covering. Failure here always goes to the full tests.
    """
    if center is None:
        center = tuple(sum(axis) / len(balls) for axis in zip(*balls))
    rays = [sub(x, center) for x in balls]
    side = None
    for f in faces:
        i, j, k = f[:3]
        sign = _ball_sign(det(rays[i], rays[j], rays[k]))
        if not sign or (side is not None and sign != side):
            return False
        side = sign
    for v, ring in enumerate(links):
        # At most four steps cannot accumulate two turns.
        if len(ring) <= 4:
            continue
        # Count crossings of a generic line in the projected tangent plane.
        signs = [det(rays[v], rays[ring[0]], rays[i]) for i in ring]
        second = [det(rays[v], rays[ring[1]], rays[i]) for i in ring]
        for t in range(1, len(ring) + 2):
            row = [_ball_sign(a + t * b) for a, b in zip(signs, second)]
            if all(row):
                if sum(x != y for x, y in zip(row, row[1:] + row[:1])) != 2:
                    return False
                break
        else:
            return False
    return True


def _halfspaces(rows, dim):
    """Exact fixed-dimensional feasibility of a.x+b >= 0.

    If the current witness violates the next inequality, any feasible part
    of the previous convex set must meet its boundary plane. Eliminate one
    nonzero coefficient there, retaining equalities and all boundary points.
    """
    point = [A(0)] * dim
    for i, row in enumerate(rows):
        if (dot(row[:-1], point) + row[-1]).sign() >= 0:
            continue
        j = next((k for k in range(dim) if row[k]), None)
        if j is None:
            return None
        substitution = [-v / row[j] for k, v in enumerate(row) if k != j]
        restricted = []
        for prev in rows[:i]:
            reduced = prev[:j] + prev[j + 1 :]
            restricted.append(add(reduced, scale(substitution, prev[j])))
        point = _halfspaces(restricted, dim - 1)
        if point is None:
            return None
        point.insert(j, dot(substitution[:-1], point) + substitution[-1])
    return point


def strict_center(faces, balls, orientation, *, iterations=48):
    """Return a center satisfying all strict half-space tests on balls, if found."""
    # Projections only propose a point. Accept one only after all strict
    # inequalities hold on the outward-rounded planes. Equality and failed
    # proposals fall through to exact closed-halfspace feasibility.
    planes = [(scale(_vector_normal(balls, *f[:3]), orientation), balls[f[0]]) for f in faces]
    floating = [(tuple(map(float, n)), tuple(map(float, b))) for n, b in planes]
    for inset in (0.01, 0.001, 0.0001, 0.00001):
        trial = [float(sum(axis) / len(balls)) for axis in zip(*balls)]
        for _ in range(iterations):
            for normal, base in floating:
                excess = sum(a * (t - c) for a, t, c in zip(normal, trial, base)) + inset
                length = dot(normal, normal)
                if excess > 0 and length > 0:
                    trial = [t - a * (excess / length) for t, a in zip(trial, normal)]
            candidate = tuple(map(arb, trial))
            if all(dot(n, sub(candidate, b)) < 0 for n, b in planes):
                return candidate
    return None


def _closed_kernel(faces, points, balls):
    """For an embedded sphere, intersect all inward closed halfspaces."""

    def volume6(x):
        return sum(det(x[f[0]], x[f[i]], x[f[i + 1]]) for f in faces for i in range(1, len(f) - 1))

    orientation = _ball_sign(volume6(balls)) or volume6(points).sign()
    if not orientation:
        return False
    if strict_center(faces, balls, orientation) is not None:
        return True
    rows = []
    for face in faces:
        normal = scale(_vector_normal(points, *face[:3]), -orientation)
        rows.append(normal + (-dot(normal, points[face[0]]),))
    return _halfspaces(rows, 3) is not None


class _Position:
    """Filtered orientation predicates with exact qqbar fallback at zero."""

    def __init__(self, faces, points, balls, field=None):
        self.field = field
        self.high_degree = any(z.degree() > 4 for p in points for z in p)
        self.points, self.balls = points, balls
        self.planes = {tuple(f[:3]): frozenset(f) for f in faces}
        self.normals = {p: _vector_normal(balls, *p) for p in self.planes}
        self.exact_normals = {}
        self.signs = {}

    def orient(self, a, b, c, d):
        """Sign of ((b-a) x (c-a)) . (d-a)."""
        plane = a, b, c
        if d in plane or d in self.planes.get(plane, ()):
            return 0
        key = a, b, c, d
        if key in self.signs:
            return self.signs[key]
        if plane not in self.normals:
            self.normals[plane] = _vector_normal(self.balls, a, b, c)
        s = _ball_sign(dot(self.normals[plane], sub(self.balls[d], self.balls[a])))
        if s == 0 and self.field:
            s = self.field.orient(a, b, c, d)
        elif s == 0:
            if plane not in self.exact_normals:
                self.exact_normals[plane] = _vector_normal(self.points, a, b, c)
            s = dot(self.exact_normals[plane], sub(self.points[d], self.points[a])).sign()
        self.signs[key] = s
        return s

    def planar_side(self, f, a, b, c):
        """Turn at three coplanar points, relative to f's oriented normal."""
        if c == a or c == b:
            return 0
        plane = tuple(f[:3])
        s = _ball_sign(dot(self.normals[plane], _vector_normal(self.balls, a, b, c)))
        if not s:
            if plane not in self.exact_normals:
                self.exact_normals[plane] = _vector_normal(self.points, *plane)
            s = dot(self.exact_normals[plane], _vector_normal(self.points, a, b, c)).sign()
        return s

    def embedded(self, faces, edges):
        """Check every edge against every convex panel, including flat contacts.

        A pair of convex polygons meeting beyond their prescribed common
        subface must have some boundary segment touching the other polygon
        beyond its prescribed incidence. In one plane the separating axes
        are the panel's edge normals and the tested segment's normal.
        """
        for f in faces:
            boundary = list(zip(f, f[1:] + f[:1]))
            signs = [self.orient(*f[:3], i) for i in range(len(self.points))]
            for a, b in edges:
                if a in f and b in f:
                    if (a, b) not in boundary and (b, a) not in boundary:
                        return False
                    continue
                left, right = signs[a], signs[b]
                if left and right:
                    if left == right:
                        continue
                    # The segment-plane crossing is outside the panel exactly
                    # when the signed edge tests have both signs.
                    seen = set()
                    for i, j in boundary:
                        seen.add(self.orient(a, b, i, j))
                        if 1 in seen and -1 in seen:
                            break
                    else:
                        return False
                elif left or right:
                    v = b if left else a
                    if v not in f and all(self.planar_side(f, i, j, v) >= 0 for i, j in boundary):
                        return False
                elif a in f or b in f:
                    x, y = (a, b) if a in f else (b, a)
                    if not any(
                        self.planar_side(f, i, j, y) < 0 for i, j in boundary if x in (i, j)
                    ):
                        return False
                elif not any(
                    self.planar_side(f, i, j, a) < 0 and self.planar_side(f, i, j, b) < 0
                    for i, j in boundary
                ):
                    sides = {self.planar_side(f, a, b, v) for v in f}
                    if sides != {1} and sides != {-1}:
                        return False
        return True

    def interior(self, faces):
        """Every boundary vertex lies on some supporting triple plane."""
        vertices = tuple(range(len(self.points)))
        remaining = set(vertices)

        def support(a, b, c):
            if self.field or self.high_degree:
                # A single pair on strictly opposite sides rules out a
                # supporting plane, even when many other signs are zero.
                n = _vector_normal(self.balls, a, b, c)
                signs = {_ball_sign(dot(n, sub(p, self.balls[a]))) for p in self.balls}
                if 1 in signs and -1 in signs:
                    return False
            side, on = 0, []
            for d in vertices:
                s = self.orient(a, b, c, d)
                if not s:
                    on.append(d)
                elif side == -s:
                    return False
                else:
                    side = s
            if side:
                remaining.difference_update(on)
            return bool(side)

        for f in faces:
            if remaining.intersection(f):
                support(*f[:3])
        for a in sorted(remaining):
            if a in remaining:
                for b, c in combinations((v for v in vertices if v != a), 2):
                    if support(a, b, c):
                        break
        return sorted(remaining)


_hash = bind("qqbar_hash", [ptr], ulong)


class Distances:
    """Reuse equal squared differences across axes, vertices and poses."""

    def __init__(self):
        self.values = {}
        self.count = 0
        self.parts = {}
        self.lengths = {}

    def index(self, x):
        """Assign distinct positive indices to distinct magnitudes, then restore the sign."""
        sign = x.sign()
        if not sign:
            return 0
        magnitude = x if sign > 0 else -x
        # A hash is only a lookup hint. Equality is always checked in qqbar.
        bucket = self.values.setdefault(_hash(magnitude.p), [])
        for value, index in bucket:
            if value == magnitude:
                return sign * index
        self.count += 1
        bucket.append((magnitude, self.count))
        return sign * self.count

    def for_points(self, xyz):
        """Return the exact function (i,j) -> |xyz[i] - xyz[j]|²."""
        xyz = tuple(map(tuple, xyz))
        keys = [tuple(self.index(v) for v in p) for p in xyz]

        def distance(i, j):
            terms = []
            for axis, (a, b) in enumerate(zip(keys[i], keys[j], strict=True)):
                if a == b:
                    continue
                # (x-y)² depends on the two magnitudes as an unordered pair
                # and on whether their signs differ. Zero has index zero.
                small, large = sorted((abs(a), abs(b)))
                term = (small, large if a * b >= 0 else -large)
                if term not in self.parts:
                    dx = xyz[i][axis] - xyz[j][axis]
                    self.parts[term] = dx * dx
                terms.append(term)
            key = tuple(sorted(terms))
            if key not in self.lengths:
                self.lengths[key] = sum((self.parts[t] for t in key), A(0))
            return self.lengths[key]

        return distance


class _Metric:
    """Disjoint intervals decide inequality. Equality always requires proof."""

    def __init__(self, balls, chords, distance):
        self.balls = {
            (i, j): norm(sub(balls[i], balls[j]))
            for i, j in combinations(range(len(balls)), 2)
            if (i, j) not in chords
        }
        self.exact = {}
        self.distance = distance

    def value(self, pair):
        if pair not in self.exact:
            self.exact[pair] = self.distance(*pair)
        return self.exact[pair]

    def matches(self, pair, other, image):
        if self is other and pair == image:
            return True
        return self.balls[pair].overlaps(other.balls[image]) and self.value(pair) == other.value(
            image
        )


class Geometry:
    """Verify complete poses, retaining the two proper classes of each chiral body.

    A single checked surface supplies the oriented faces, links and symmetries.
    All candidate placements use its dense labels and unit edge length.
    """

    def __init__(self, surface):
        self.surface = surface
        self.faces = surface.faces
        self.n = surface.n
        self.links = surface.links
        self.edges = surface.edges
        self.chords = {}
        for f in self.faces:
            for i, v in enumerate(f):
                for j in range(i):
                    key = tuple(sorted((v, f[j])))
                    value = chord(len(f), i - j)
                    if self.chords.setdefault(key, value) != value:
                        raise Unresolved("Incompatible face chords")
        self._orbits = []
        self._items = []
        self._metric = Distances()
        self._recent = []

    def _equivalent(self, one, two, reversing=False):
        """Compare complete distance matrices under all allowed relabellings."""
        for sign, permutation in self.surface.automorphisms:
            if reversing and sign > 0:
                continue
            # Prescribed chords are already exact and invariant under every
            # map automorphism. All remaining distances must also agree.
            if all(
                one.matches(pair, two, tuple(sorted((permutation[pair[0]], permutation[pair[1]]))))
                for pair in one.balls
            ):
                return True
        return False

    def submit(self, points, field=None):
        """Accept only exact complete embeddings with nonempty closed kernel.

        False is a proved exclusion of this pose only. Duplicate admissible
        poses return True. The caller is responsible for exhaustive coverage.
        """
        if len(points) != self.n or (
            isinstance(points, dict) and set(points) != set(range(self.n))
        ):
            raise Unresolved("Incomplete exact placement")
        xyz = [tuple(x if isinstance(x, A) else A(x) for x in points[i]) for i in range(self.n)]
        if any(len(p) != 3 for p in xyz):
            raise Unresolved("Three coordinates required")
        for prev, verdict in self._recent:
            if xyz == prev:
                return verdict
        verdict = self._check(xyz, field)
        self._recent = [(xyz, verdict)] + self._recent[:15]
        return verdict

    def strict_certificate(self, balls):
        """A strict kernel and a single radial winding certify the entire embedding."""
        if radial(self.faces, self.links, balls):
            return "strict barycentric kernel and one radial winding"
        return None

    def mirror(self, xyz):
        """Reflect in the base plane to report the second hand of a chiral class."""
        return [(x, y, -z) for x, y, z in xyz]

    def representatives(self):
        """Return a copy of the record list, in discovery order."""
        return list(self._items)

    def _check(self, xyz, field):
        if any(xyz[i] == xyz[j] for i, j in combinations(range(self.n), 2)):
            return False
        if len(self._metric.parts) > 8192:
            self._metric = Distances()
        distance = field.distance if field else self._metric.for_points(xyz)
        for (i, j), value in self.chords.items():
            if distance(i, j) != value:
                return False
        with ctx.workprec(144):
            balls = [tuple(arb_of(x) for x in p) for p in xyz]
            location = _Position(self.faces, xyz, balls, field)
            method = self.strict_certificate(balls)
            if method is None:
                if not location.embedded(self.faces, self.edges):
                    return False
                if not _closed_kernel(self.faces, xyz, balls):
                    return False
                method = "edge-panel incidence and closed halfspaces"
            distances = _Metric(balls, self.chords, distance)
            if any(self._equivalent(distances, prev) for prev in self._orbits):
                return True
            # The exact metric determines a full-dimensional placement up to
            # O(3). An improper symmetry of an embedded oriented sphere must
            # reverse the map orientation, and conversely.
            chiral = not self._equivalent(distances, distances, reversing=True)
            interior = location.interior(self.faces)
        self._orbits.append(distances)
        for mirror in range(1 + chiral):
            model = self.mirror(xyz) if mirror else xyz
            self._items.append(
                dict(
                    coordinates=[[x.text() for x in row] for row in model],
                    vertex_order=list(range(self.n)),
                    interior_vertices=interior,
                    chiral=chiral,
                    reflected=bool(mirror),
                    geometry_proof=method,
                    proper_embedding=True,
                    kernel_nonempty=True,
                )
            )
        return True

    def frame_images(self, points, base, vertices):
        """Enclose both choices of normal for every image of an ordered base.

        Input points are balls at the caller's precision. Only the requested
        vertices appear in the flat vectors used for root isolation. An image
        is a hint until a uniqueness proof accounts for the terminal.
        """
        first, second, third = base[:3]
        sin = arb_of(sine(2, len(base)))
        if not sin > 0:
            raise Unresolved("Uncertain base angle")
        for _, perm in self.surface.automorphisms:
            a, b, c = (points[perm[i]] for i in (first, second, third))
            ex = sub(b, a)
            ez = scale(cross(ex, sub(c, a)), 1 / sin)
            ey = cross(ez, ex)
            image = []
            for v in vertices:
                delta = sub(points[perm[v]], a)
                image.extend((dot(delta, ex), dot(delta, ey), dot(delta, ez)))
            yield image
            yield [-x if i % 3 == 2 else x for i, x in enumerate(image)]

    def images(self, points, base):
        """Full vertex rows for the fixed frame of a one-angle walk."""
        with ctx.workprec(144):
            balls = [tuple(arb_of(v) for v in row) for row in points]
            for image in self.frame_images(balls, base, range(self.n)):
                yield [tuple(image[i : i + 3]) for i in range(0, len(image), 3)]
