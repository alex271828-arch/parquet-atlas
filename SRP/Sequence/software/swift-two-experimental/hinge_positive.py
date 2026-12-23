"""Certify signed-hinge terminals without using a realization catalogue.

Each terminal is developed in a pinned regular face. Cartesian uniqueness
always uses unrestricted labelled vertices. A symmetry search proposes
an exact point by interval existence in reduced coordinates. Failure of
a proposal never excludes a terminal.

ROOT means a verified realization accounts for every admissible solution in
the Cartesian enclosure. As in Tor, a cached uniqueness neighborhood may
also cover empty subboxes. UNKNOWN requests further subdivision or OPEN.
"""

from itertools import combinations
from math import inf, isfinite, nextafter

import walk_two
from flint import arb, arb_mat, ctx, fmpq_mat
from geometry import Geometry, Unresolved, _automorphisms, _radial, add, cross, det, dot, scale, sub
from geo_lib.algebraic import arb_of, cosine, sine
from planner import polygon
from roots import Isolator


def _edge(a, b):
    return (a, b) if a < b else (b, a)


def _ball(lo, hi):
    lo, hi = float(lo), float(hi)
    if not (isfinite(lo) and isfinite(hi) and lo <= hi):
        raise ValueError("Expected finite ordered binary64 endpoints")
    return arb(lo).union(arb(hi))


def _bounds(x):
    return [nextafter(float(x.lower()), -inf), nextafter(float(x.upper()), inf)]


def _vector(p, q, x, y):
    return tuple(a * x + b * y for a, b in zip(p, q))


def _develop(model, folds):
    """Transport whole frames to avoid repeatedly differencing vertex boxes."""
    faces = model.faces
    points = [None] * model.geometry.n
    states = {
        model.base: (
            0,
            (arb(1), arb(0), arb(0)),
            (arb(0), arb(1), arb(0)),
            (arb(0), arb(0), arb(1)),
        )
    }
    for v, p in model.iso.fixed.items():
        points[v] = tuple(arb_of(a) for a in p)
    queue = [model.base]
    for i in queue:
        f = faces[i]
        j, x, y, n = states[i]
        o = points[f[j]]
        for k, (u, v, c, s) in enumerate(model.polygons[len(f)]):
            a, b = f[(j + k) % len(f)], f[(j + k + 1) % len(f)]
            q = add(o, _vector(x, y, u, v))
            if points[a] is not None:
                if any(not t.overlaps(r) for t, r in zip(q, points[a])):
                    return "EMPTY", None
                q = tuple(t.intersection(r) for t, r in zip(q, points[a]))
            points[a] = q
            h = folds.get(_edge(a, b))
            if h is None:
                continue
            h0, h1 = h
            opposite, pivot = model.directed[b, a]
            # In frame (e, f, n), e points from a to b. Rotation about e
            # sends n to c*n-s*f. The new face starts with the edge b->a.
            tangent = _vector(x, y, -s, c)
            z = _vector(n, tangent, h0, -h1)
            if opposite in states:
                if any(not t.overlaps(r) for t, r in zip(z, states[opposite][3])):
                    return "EMPTY", None
            else:
                states[opposite] = (pivot, _vector(x, y, -c, -s), _vector(tangent, n, -h0, -h1), z)
                queue.append(opposite)
    if any(p is None for p in points):
        return "UNKNOWN", None
    return None, points


def _equations(faces, edges, sym, guess, frame):
    """Eliminate linear constraints over Q, then span *all* chord equations.

    The proposed frame reflects x, and optionally z, separately.
    We can choose signs of unit segments exchanged by a reflection to seek
    one witness. The proof of uniqueness never uses them.
    """
    n = 3 * len(guess)
    rows = []
    for axis, perm in zip((0, 2), sym):
        for v, w in enumerate(perm):
            for j in range(3):
                row = [0] * (n + 1)
                row[3 * v + j] += 1
                row[3 * w + j] += 1 if j == axis else -1
                rows.append(row)
            if v < w and (v, w) in edges:
                row = [0] * (n + 1)
                row[3 * v + axis] = 2
                row[-1] = 1 if guess[v][axis] > 0 else -1
                rows.append(row)
    if frame is None:
        pins = [1]  # Two perpendicular mirrors leave one translation.
    else:
        # A single mirror leaves translations in y,z and rotation about x.
        # Anchor the fixed point v at zero, with a,b in the xy-plane.
        v, a, b = frame
        pins = [3 * v + 1, 3 * v + 2, 3 * a + 2]
    for index in pins:
        row = [0] * (n + 1)
        row[index] = 1
        rows.append(row)
    for f in faces:
        if len(f) == 4:
            for j in range(3):
                row = [0] * (n + 1)
                for t, v in enumerate(f):
                    row[3 * v + j] = (-1) ** t
                rows.append(row)
    A, rank = fmpq_mat(rows).rref()
    pivots = {next(j for j in range(n + 1) if A[i, j]): i for i in range(rank)}
    if n in pivots:
        return None
    free = [i for i in range(n) if i not in pivots]
    d = len(free)
    if not 0 < d <= 40:
        return None
    affine = []
    for v in range(n):
        if v in pivots:
            i = pivots[v]
            affine.append([-A[i, k] for k in free] + [A[i, n]])
        else:
            affine.append([int(v == k) for k in free] + [0])
    cols = [(i, j) for i in range(d + 1) for j in range(i + 1)]
    polys = []
    chords = {_edge(a, b) for f in faces for a, b in combinations(f, 2)}
    for a, b in sorted(chords):
        p = [0] * len(cols)
        for k in range(3):
            u = [x - y for x, y in zip(affine[3 * a + k], affine[3 * b + k])]
            for t, (i, j) in enumerate(cols):
                if u[i] and u[j]:
                    p[t] += u[i] * u[j] * (1 if i == j else 2)
        p[-1] -= 1 if (a, b) in edges else 2
        if any(p):
            polys.append(p)
    if not polys:
        return None
    A, rank = fmpq_mat(polys).rref()
    if rank != d:
        return None
    polys = [[(i, j, arb(A[k, t])) for t, (i, j) in enumerate(cols) if A[k, t]] for k in range(d)]
    return free, affine, polys


def _exist(free, affine, polys, guess):
    """A validated continuous fixed-point map proves a common exact root."""
    d = len(free)
    center = [guess[i // 3][i % 3].mid() for i in free]

    def correction(r):
        x = center + [arb(1)]
        J = arb_mat(d, d)
        rhs = []
        for k, poly in enumerate(polys):
            value = arb(0)
            for i, j, a in poly:
                value += a * x[i] * x[j]
                if i < d:
                    J[k, i] += a * x[j]
                if j < d:
                    J[k, j] += a * x[i]
                if r and i < d and j < d:
                    value += a * arb(0, r * r)
            rhs.append(-value)
        return J.solve(arb_mat(d, 1, rhs)).entries()

    for _ in range(10):
        delta = correction(0)
        if any(not v.is_finite() for v in delta):
            return None
        center = [(c + t).mid() for c, t in zip(center, delta)]
        if all(abs(t) < arb(2) ** -195 for t in delta):
            break
    r = arb(2) ** -168
    # For |h|<=r we have F(c+h)=F(c)+J(c)h+Q(h). Thus every value
    # of -J(c)^(-1) (F(c)+Q(h)) lies in correction(r). Strict inclusion
    # gives existence by Brouwer. The rational row span ensures every
    # original edge and diagonal holds simultaneously at the fixed point.
    if not all(abs(t) < r for t in correction(r)):
        return None
    x = [t + arb(0, r) for t in center] + [arb(1)]
    flat = [sum(a * t for a, t in zip(row, x)) for row in affine]
    return [tuple(flat[i : i + 3]) for i in range(0, len(flat), 3)]


def _profiles(faces, edges, perms):
    if not all(len(f) in (3, 4) for f in faces):
        return
    reflections = []
    for sign, p in perms:
        if sign != -1 or any(p[p[i]] != i for i in range(len(p))):
            continue
        e = next(((a, b) for a, b in sorted(edges) if p[a] == b), None)
        if e:
            reflections.append((p, e))
    for (p, e), (q, f) in combinations(reflections, 2):
        if all(p[q[i]] == q[p[i]] for i in range(len(p))):
            yield (p, q), e, f, None

    # A reflected triangular face fixes a frame even if the map has no
    # second mirror. Try one frame per permutation. A failed witness
    # proposal leaves the terminal available for general isolation.
    triangles = [face for face in faces if len(face) == 3]
    for p, _ in reflections:
        for f in triangles:
            if sorted(p[i] for i in f) != sorted(f):
                continue
            swapped = [i for i in f if p[i] != i]
            if len(swapped) != 2:
                continue
            a, b = sorted(swapped)
            v = next(i for i in f if p[i] == i)
            yield (p,), (a, b), None, (v, a, b)
            break


def _symmetric(faces, edges, profiles, data):
    """Generate witnesses only. No symmetry assumption enters exclusions."""
    for pair, (a, b), second, frame in profiles:
        if frame is None:
            c, d = second
            x, z = sub(data[b], data[a]), sub(data[d], data[c])
            if abs(dot(x, z).mid()) > 0.005:
                continue
            y = cross(z, x)
            origin = [
                dot(x, add(data[a], data[b])) / 2,
                dot(y, data[0]),
                dot(z, add(data[c], data[d])) / 2,
            ]
        else:
            v, a, b = frame
            # v,a,b form a unit triangle. The altitude from v is sqrt(3)/2.
            x = sub(data[a], data[b])
            y = scale(sub(add(data[a], data[b]), scale(data[v], 2)), 1 / arb(3).sqrt())
            z = cross(x, y)
            origin = [dot(axis, data[v]) for axis in (x, y, z)]
        guess = [tuple(dot(p, u) - t for u, t in zip((x, y, z), origin)) for p in data]
        if any(
            abs((guess[v][k] + (-1 if k != j else 1) * guess[w][k]).mid()) > 0.01
            for j, perm in zip((0, 2), pair)
            for v, w in enumerate(perm)
            for k in range(3)
        ):
            continue
        eq = _equations(faces, edges, pair, guess, frame)
        if eq is None:
            continue
        try:
            points = _exist(*eq, guess)
        except (ArithmeticError, ValueError):
            continue
        if points is None:
            continue
        if frame is not None:
            # Fix the signs of the chosen axes in the exported gauge.
            v, a, b = frame
            if not (points[a][0] > 0 and points[a][1] > 0):
                continue
        yield points, pair, frame


def _kernel_excluded(faces, points):
    """Test whether a nonnegative sum of outward halfspaces excludes the hull.

    The signs of the consistently oriented, triangulated surface volume
    orient all normals outwards for every embedding in the box. For any
    kernel point x one must have n_i.x <= c_i simultaneously. A kernel
    point lies in the convex hull, so a nonnegative sum of n_i.x - c_i
    strictly positive on every vertex certifies infeasibility.

    Repeated projections merely propose the weights. Only Arb comparisons
    on the original enclosures can reject, even for a degenerate pose.
    """
    volume = sum(
        det(points[f[0]], points[f[j]], points[f[j + 1]])
        for f in faces
        for j in range(1, len(f) - 1)
    )
    if not volume.is_finite() or 0 in volume:
        return False
    sign = 1 if volume > 0 else -1
    normals = []
    offsets = []
    for face in faces:
        a, b, c = (points[v] for v in face[:3])
        normal = scale(cross(sub(b, a), sub(c, a)), sign)
        normals.append(normal)
        offsets.append(dot(normal, a))

    directions = [tuple(float(t.mid()) for t in n) for n in normals]
    constants = [float(t.mid()) for t in offsets]
    x, y, z = [float(sum(axis).mid() / len(points)) for axis in zip(*points)]
    weights = [0.0] * len(faces)
    for _ in range(8):
        for _ in range(2):
            moved = False
            for i, (u, v, w) in enumerate(directions):
                violation = u * x + v * y + w * z - constants[i]
                if violation <= 0:
                    continue
                norm = u * u + v * v + w * w
                if norm < 1e-12:
                    return False
                step = violation / norm
                weights[i] += step
                if not isfinite(weights[i]) or weights[i] < 0:
                    return False
                x -= u * step
                y -= v * step
                z -= w * step
                moved = True
            if not moved:
                return False
        active = [i for i, t in enumerate(weights) if t > 0]
        if not active:
            return False
        normal = tuple(sum(weights[i] * normals[i][j] for i in active) for j in range(3))
        offset = sum(weights[i] * offsets[i] for i in active)
        if all(dot(normal, p) > offset for p in points):
            return True
    return False


def _boundary_status(points):
    """Strict support or strict barycentric containment certifies every label."""
    vertices = range(len(points))
    interior = []
    for i in vertices:
        nearby = [sub(q, points[i]) for j, q in enumerate(points) if j != i]
        # A normal to a triple need not support the hull at that triple.
        # It only needs to separate i strictly from all other points.
        normals = (cross(sub(b, a), sub(c, a)) for a, b, c in combinations(nearby, 3))
        if any(
            all(dot(n, t) > 0 for t in nearby) or all(dot(n, t) < 0 for t in nearby)
            for n in normals
        ):
            continue
        for p, q, r, s in combinations(nearby, 4):
            z = [det(q, r, s), -det(p, r, s), det(p, q, s), -det(p, q, r)]
            if all(u > 0 for u in z) or all(u < 0 for u in z):
                interior.append(i)
                break
        else:
            return None
    return interior


def _strict(faces, links, points):
    """Use the same radial embedding proof with a trial strict kernel point."""
    if _radial(faces, links, points):
        return True
    # Try a different radial center near the face half-space intersection.
    vol = sum(
        det(points[f[0]], points[f[j]], points[f[j + 1]])
        for f in faces
        for j in range(1, len(f) - 1)
    )
    if 0 in vol:
        return False
    sign = 1 if vol > 0 else -1
    planes = []
    for f in faces:
        p, q, r = (points[i] for i in f[:3])
        n = scale(cross(sub(q, p), sub(r, p)), sign)
        planes.append((list(map(float, n)), list(map(float, p))))
    t = [float(sum(k) / len(points)) for k in zip(*points)]
    for epsilon in [0.01, 0.001, 0.0001, 0.00001]:
        for _ in range(80):
            for n, p in planes:
                h = sum(a * (b - c) for a, b, c in zip(n, t, p)) + epsilon
                d = sum(a * a for a in n)
                if h > 0 and d > 0:
                    t = [b - a * h / d for a, b in zip(n, t)]
        center = tuple(map(arb, t))
        if not all(sign * det(*[sub(points[i], center) for i in f[:3]]) > 0 for f in faces):
            continue
        # Same crossing criterion as Tor's _radial, with this new center.
        rays = [sub(p, center) for p in points]
        for v, ring in enumerate(links):
            if len(ring) <= 4:
                continue
            a = [det(rays[v], rays[ring[0]], rays[i]) for i in ring]
            b = [det(rays[v], rays[ring[1]], rays[i]) for i in ring]
            for k in range(1, len(ring) + 2):
                row = [x + k * y for x, y in zip(a, b)]
                if all(0 not in x for x in row):
                    if sum((x > 0) != (y > 0) for x, y in zip(row, row[1:] + row[:1])) != 2:
                        return False
                    break
            else:
                return False
        return True
    return False


class Positive:
    """Use one instance throughout the search on a given labelled face list.

    folds[(a,b)] = (cos_lo,cos_hi,sin_lo,sin_hi), a<b, finite binary64
    endpoints. By default the axis a->b takes the oriented normal of its
    incident face containing a->b to the normal of the other face. Set
    joint=True for the opposite signs used in the link walk next->previous.
    """

    def __init__(self, faces, joint=False, refined=False):
        labels, self.faces = walk_two.normalize(faces)
        self.labels = labels
        self.ids = {a: i for i, a in enumerate(labels)}
        self.joint = joint
        self.refined = refined
        self.base = max(range(len(self.faces)), key=lambda i: len(self.faces[i]))
        self.directed = {
            (v, f[(j + 1) % len(f)]): (i, j)
            for i, f in enumerate(self.faces)
            for j, v in enumerate(f)
        }
        with ctx.workprec(256):
            self.polygons = {
                m: [
                    tuple(map(arb_of, (x, y, cosine(2 * i, m), sine(2 * i, m))))
                    for i, (x, y, z) in enumerate(polygon(m))
                ]
                for m in set(map(len, self.faces))
            }
            self.geometry = Geometry(self.faces)
            base = self.faces[self.base]
            self.iso = Isolator(self.faces, dict(zip(base, polygon(len(base)))))
            self.maps = tuple(_automorphisms(self.faces, len(labels)))
            self.profiles = [
                p
                for p in _profiles(self.faces, self.geometry.edges, self.maps)
                if refined or p[-1] is None
            ]
        self._images = []
        self._items = []

    def _images_of(self, points):
        # For each orbit, both rigid motions fixing the ordered base face.
        a, b, c = self.faces[self.base][:3]
        sin = arb_of(sine(2, len(self.faces[self.base])))
        for _, perm in self.maps:
            p = points[perm[a]]
            ex = sub(points[perm[b]], p)
            ez = scale(cross(ex, sub(points[perm[c]], p)), 1 / sin)
            ey = cross(ez, ex)
            image = [
                dot(sub(points[perm[v]], p), axis) for v in self.iso.free for axis in (ex, ey, ez)
            ]
            yield image
            yield [-x if i % 3 == 2 else x for i, x in enumerate(image)]

    def _matches(self, x):
        return any(all(a.overlaps(b) for a, b in zip(x, y)) for y in self._images)

    def _unique_image(self, x, choice):
        """Certify uniqueness against a previously proved witness in the same frame."""
        iso = self.iso
        for y in self._images:
            if not all(a.overlaps(b) for a, b in zip(x, y)):
                continue
            # Direct interval elimination can fail on a regular family.
            # Every segment from the witness to a possible root stays in
            # this hull. Its mean Jacobian A lies in J. A strict bound
            # ||I - C A||_inf < 1 makes A invertible for every such segment.
            hull = [a.union(b) for a, b in zip(x, y)]
            jac, _ = iso._system(hull, choice)
            mid = arb_mat(iso.n, iso.n, [t.mid() for t in jac.entries()])
            try:
                product = mid.inv() * jac
            except ZeroDivisionError:
                continue
            if all(
                sum(abs(t - int(i == j)) for j, t in enumerate(row)) < 1
                for i, row in enumerate(product.tolist())
            ):
                return True
        return False

    def _implicit(self, x, choice, points):
        for pos, pair, frame in _symmetric(self.faces, self.geometry.edges, self.profiles, points):
            if not _strict(self.faces, self.geometry.links, pos):
                continue
            interior = _boundary_status(pos)
            if interior is None:
                continue
            images = list(self._images_of(pos))
            for y in images:
                if not all(a.overlaps(b) for a, b in zip(x, y)):
                    continue
                if self._matches(y):
                    continue
                # Only now, with a proved admissible witness, check all
                # labelled solutions, even asymmetric ones, in the full box.
                if not self.iso._isolate(x, choice, None, y):
                    continue
                self._images.extend(images)
                if frame is None:
                    equations = (
                        "Unit edges, square diagonals squared two, "
                        "y[first vertex]=0 and the two listed reflections in x=0 and z=0"
                    )
                else:
                    v, a, b = (self.labels[i] for i in frame)
                    equations = (
                        "Unit edges, square diagonals squared two. "
                        f"The listed reflection in x=0 fixes vertex {v} and swaps vertices {a} and {b}. "
                        f"Vertex {v} is the origin. x[{a}]=1/2, y[{a}]>0 and z[{a}]=0."
                    )
                self._items.append(
                    dict(
                        vertex_order=self.labels,
                        interior_vertices=interior,
                        coordinate_boxes=[[_bounds(z) for z in p] for p in pos],
                        defining_equations=equations,
                        reflections=[list(t) for t in pair],
                        chiral=False,
                        reflected=False,
                        existence_proof="exact chord row reduction and interval fixed point",
                        uniqueness_proof="unrestricted Cartesian interval Jacobian",
                        geometry_proof="strict radial embedding",
                        proper_embedding=True,
                        kernel_nonempty=True,
                    )
                )
                return True
        return False

    def classify(self, folds):
        try:
            with ctx.workprec(256):
                return self._classify(folds)
        except (ArithmeticError, Unresolved):
            return "UNKNOWN"

    def _classify(self, folds):
        rotations = {}
        for (u, v), (cl, ch, sl, sh) in folds.items():
            a, b = self.ids[u], self.ids[v]
            if a >= b or (a, b) not in self.directed:
                raise ValueError("Use directed fold keys in increasing label order")
            c, s = _ball(cl, ch), _ball(sl, sh)
            if 1 not in c * c + s * s:
                return "EMPTY"
            rotations[a, b] = c, -s if self.joint else s
        verdict, points = _develop(self, rotations)
        if verdict:
            return verdict
        if self.refined and _kernel_excluded(self.faces, points):
            return "IMPROPER"
        iso = self.iso
        x = [z for i in iso.free for z in points[i]]
        if not x or not all(z.is_finite() for z in x):
            return "UNKNOWN"
        for _, _, p, region in iso.cache:
            if p is None and all(a.contains(b) for a, b in zip(region, x)):
                return "ROOT"
        if iso._excluded(x):
            return "EMPTY"
        choice = iso._selection([float(z.mid()) for z in x])
        if choice is None:
            return "UNKNOWN"
        for _ in range(5):
            for y in self._images:
                if all(a.overlaps(b) for a, b in zip(x, y)) and iso._isolate(x, choice, None, y):
                    return "ROOT"
            if max(a.rad() for a in x) < 1e-12:
                break
            prev = max(a.rad() for a in x)
            x = iso._contract(x, choice)
            if x is None or iso._excluded(x):
                return "EMPTY"
            if max(a.rad() for a in x) >= prev * 0.98:
                break
        points = points[:]
        for i, v in enumerate(iso.free):
            points[v] = tuple(x[3 * i : 3 * i + 3])
        if self.profiles and self._implicit(x, choice, points):
            return "ROOT"
        if self._matches(x):
            if self.refined and self._unique_image(x, choice):
                return "ROOT"
            return "UNKNOWN"
        old = len(self.geometry.realizations())
        status, p = iso.classify([[_bounds(a) for a in q] for q in points])
        if status == "EQUIVALENT":
            return "ROOT"
        if status != "ROOT":
            return status
        field = iso.fields.get(id(p), (None, None))[1]
        vals = [tuple(arb_of(a) for a in q) for q in p]
        images = list(self._images_of(vals))
        if self._matches(images[0]):
            return "UNKNOWN"
        if not self.geometry.submit(p, field):
            return "IMPROPER"
        self._images.extend(images)
        self._items.extend(self.geometry._items[old:])
        return "ROOT"

    def realizations(self):
        """Return one record per proper class, stable among equal counts."""
        ordered = sorted(self._items, key=lambda item: len(item["interior_vertices"]))
        result = []
        for i, item in enumerate(ordered, 1):
            row = dict(
                item,
                id=i,
                vertex_order=self.labels,
                interior_vertices=[self.labels[v] for v in item["interior_vertices"]],
            )
            if "reflections" in item:
                row["reflections"] = [[self.labels[v] for v in p] for p in item["reflections"]]
            result.append(row)
        return result
