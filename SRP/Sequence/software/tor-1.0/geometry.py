"""Exact geometric admissibility and unlabelled proper-isometry orbits."""
from itertools import combinations

from flint import arb, ctx
from geo_lib.algebraic import (
    A, add, arb_of, chord, cosine, cross, det, dot, norm, scale, sine, sub,
)
from pass_input import orient_faces
from geo_lib.metric import Distances


class Unresolved(Exception):
    """An inconclusive geometric check cannot close a branch."""


def _automorphisms(faces, n):
    """Extend a directed edge, with either choice of side, across the sphere."""
    def darts(reverse):
        result = {}
        for f in faces:
            if reverse:
                f = f[::-1]
            for i, a in enumerate(f):
                b = f[(i+1) % len(f)]
                result[a, b] = (b, f[(i+2) % len(f)])
        return result

    source = darts(False)
    start = next(iter(source))
    for sign, target in [(1, source), (-1, darts(True))]:
        for image in target:
            perm, inverse, reached = {}, {}, {}
            stack = [(start, image)]
            while stack:
                u, v = stack.pop()
                if u in reached:
                    if reached[u] != v:
                        break
                    continue
                reached[u] = v
                i, j = u[0], v[0]
                if perm.setdefault(i, j) != j or inverse.setdefault(j, i) != i:
                    break
                stack.extend([(u[::-1], v[::-1]), (source[u], target[v])])
            else:
                if len(reached) != len(source) or len(perm) != n:
                    raise Unresolved("Disconnected map in symmetry check")
                yield sign, tuple(perm[i] for i in range(n))


def _ball_sign(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def _vector_normal(points, i, j, k):
    return cross(sub(points[j], points[i]), sub(points[k], points[i]))


def _radial(faces, links, balls):
    """Quick rigorous embedding proof for strict star centers.

    The vertex barycenter gives a candidate center. A common strict sign makes
    radial projection locally one-to-one on face and edge interiors. At each
    vertex the projected tangent rays advance in steps strictly between 0 and
    pi. They must wind once. The resulting local homeomorphism onto the sphere
    is a one-sheeted covering. Failure here always goes to the full tests.
    """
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
        for t in range(1, len(ring)+2):
            row = [_ball_sign(a+t*b) for a, b in zip(signs, second)]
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
            reduced = prev[:j] + prev[j+1:]
            restricted.append(add(reduced, scale(substitution, prev[j])))
        point = _halfspaces(restricted, dim - 1)
        if point is None:
            return None
        point.insert(j, dot(substitution[:-1], point) + substitution[-1])
    return point


def _closed_kernel(faces, points, balls):
    """For an embedded sphere, intersect all inward closed halfspaces."""
    def volume6(x):
        return sum(det(x[f[0]], x[f[i]], x[f[i+1]])
                   for f in faces for i in range(1, len(f)-1))
    orientation = _ball_sign(volume6(balls)) or volume6(points).sign()
    if not orientation:
        return False
    # Obtain a proposed center from fast orthogonal projections. Only a
    # strict sign on every original Arb face plane can accept this point.
    planes = [(scale(_vector_normal(balls, *f[:3]),orientation), balls[f[0]])
              for f in faces]
    trial = [float(sum(axis)/len(balls)) for axis in zip(*balls)]
    for inset in (0.01,0.0001):
        for _ in range(6):
            for normal, base in planes:
                x,y,z = map(float,normal)
                excess = sum(t*(c-float(b)) for t,c,b in zip((x,y,z),trial,base))+inset
                if excess > 0 and x*x+y*y+z*z > 0:
                    step = excess/(x*x+y*y+z*z)
                    trial = [c-step*t for c,t in zip(trial,(x,y,z))]
            candidate = tuple(arb(t) for t in trial)
            if all(dot(n,sub(candidate,b))<0 for n,b in planes):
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
        self.high_degree = any(z.degree()>4 for p in points for z in p)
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
            s = self.field.orient(a,b,c,d)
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
            boundary = list(zip(f, f[1:]+f[:1]))
            signs = [self.orient(*f[:3], i) for i in range(len(self.points))]
            for a, b in edges:
                if a in f and b in f:
                    if (a,b) not in boundary and (b,a) not in boundary:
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
                        seen.add(self.orient(a,b,i,j))
                        if 1 in seen and -1 in seen:
                            break
                    else:
                        return False
                elif left or right:
                    v = b if left else a
                    if v not in f and all(self.planar_side(f,i,j,v) >= 0 for i,j in boundary):
                        return False
                elif a in f or b in f:
                    x, y = (a,b) if a in f else (b,a)
                    if not any(self.planar_side(f,i,j,y) < 0
                               for i,j in boundary if x in (i,j)):
                        return False
                elif not any(self.planar_side(f,i,j,a) < 0 and self.planar_side(f,i,j,b) < 0
                             for i,j in boundary):
                    sides = {self.planar_side(f,a,b,v) for v in f}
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
                n = _vector_normal(self.balls,a,b,c)
                signs = {_ball_sign(dot(n,sub(p,self.balls[a]))) for p in self.balls}
                if 1 in signs and -1 in signs:
                    return False
            side, on = 0, []
            for d in vertices:
                s = self.orient(a,b,c,d)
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


class _Metric:
    """Disjoint intervals decide inequality. Equality always requires proof."""
    def __init__(self, balls, chords, distance):
        self.balls = {(i,j):norm(sub(balls[i],balls[j]))
                      for i,j in combinations(range(len(balls)),2) if (i,j) not in chords}
        self.exact = {}
        self.distance = distance

    def value(self, pair):
        if pair not in self.exact:
            self.exact[pair] = self.distance(*pair)
        return self.exact[pair]

    def matches(self, pair, other, image):
        if self is other and pair == image:
            return True
        return (self.balls[pair].overlaps(other.balls[image]) and
                self.value(pair)==other.value(image))


class Geometry:
    """Verify complete poses, retaining the two proper classes of each chiral body.

    Labels used by the walk are exactly 0 through n-1. All input poses fix
    unit edges. Either orientation and any map labelling may be submitted.
    """
    def __init__(self, faces):
        self.faces = orient_faces([list(f) for f in faces])
        self.n = len({v for f in self.faces for v in f})
        if {v for f in self.faces for v in f} != set(range(self.n)):
            raise ValueError("Geometry requires consecutive zero-based labels")
        self.edges, self.chords = set(), {}
        around = [{} for _ in range(self.n)]
        for f in self.faces:
            for i, v in enumerate(f):
                self.edges.add(tuple(sorted((f[i-1], v))))
                around[v][f[i-1]] = f[(i+1)%len(f)]
                for j in range(i):
                    key = tuple(sorted((v, f[j])))
                    value = chord(len(f), i-j)
                    if self.chords.setdefault(key, value) != value:
                        raise Unresolved("Incompatible face chords")
        self.links = []
        for adj in around:
            cycle = [next(iter(adj))]
            for _ in range(len(adj)-1):
                cycle.append(adj[cycle[-1]])
            self.links.append(cycle)
        self._orbits = []
        self._items = []
        self._maps = None
        self._metric = Distances()
        self._recent = []

    def _equivalent(self, one, two, reversing=False):
        """Compare complete distance matrices under all allowed relabellings."""
        if self._maps is None:
            self._maps = tuple(_automorphisms(self.faces, self.n))
            if not self._maps:
                raise Unresolved("Identity permutation missing")
        for sign, permutation in self._maps:
            if reversing and sign > 0:
                continue
            # Prescribed chords are already exact and invariant under every
            # map automorphism. All remaining distances must also agree.
            if all(one.matches(pair, two, tuple(sorted((permutation[pair[0]],permutation[pair[1]]))))
                   for pair in one.balls):
                return True
        return False

    def submit(self, points, field=None):
        """Accept only exact complete embeddings with nonempty closed kernel.

        False is a proved exclusion of this pose only. Duplicate admissible
        poses return True. The caller is responsible for exhaustive coverage.
        """
        if len(points) != self.n or (isinstance(points, dict) and
                                     set(points) != set(range(self.n))):
            raise Unresolved("Incomplete exact placement")
        xyz = [tuple(x if isinstance(x,A) else A(x) for x in points[i])
               for i in range(self.n)]
        if any(len(p) != 3 for p in xyz):
            raise Unresolved("Three coordinates required")
        for prev, verdict in self._recent:
            if xyz == prev:
                return verdict
        verdict = self._check(xyz, field)
        self._recent = [(xyz, verdict)] + self._recent[:15]
        return verdict

    def _check(self, xyz, field):
        if any(xyz[i] == xyz[j] for i,j in combinations(range(self.n),2)):
            return False
        if len(self._metric.parts) > 8192:
            self._metric = Distances()
        distance = field.distance if field else self._metric.for_points(xyz)
        for (i,j), value in self.chords.items():
            if distance(i,j) != value:
                return False
        with ctx.workprec(144):
            balls = [tuple(arb_of(x) for x in p) for p in xyz]
            location = _Position(self.faces, xyz, balls, field)
            if _radial(self.faces, self.links, balls):
                method = "strict barycentric kernel and one radial winding"
            elif (location.embedded(self.faces, self.edges)
                  and _closed_kernel(self.faces, xyz, balls)):
                method = "edge-panel incidence and closed halfspaces"
            else:
                return False
            distances = _Metric(balls, self.chords, distance)
            if any(self._equivalent(distances, prev) for prev in self._orbits):
                return True
            # The exact metric determines a full-dimensional placement up to
            # O(3). An improper symmetry of an embedded oriented sphere must
            # reverse the map orientation, and conversely.
            chiral = not self._equivalent(distances, distances, reversing=True)
            interior = location.interior(self.faces)
        self._orbits.append(distances)
        for mirror in range(1+chiral):
            model = [(x,y,-z) for x,y,z in xyz] if mirror else xyz
            self._items.append(dict(
                coordinates=[[x.text() for x in row] for row in model],
                vertex_order=list(range(self.n)), interior_vertices=interior,
                chiral=chiral, reflected=bool(mirror), geometry_proof=method,
                proper_embedding=True, kernel_nonempty=True))
        return True

    def images(self, points, base):
        """Arb enclosures of this verified orbit in the walk's fixed frame.

        The two signs below give the two isometries fixing an ordered face.
        An image is only a hint until a terminal uniqueness proof covers it.
        """
        first, second, third = base[:3]
        with ctx.workprec(144):
            sin = arb_of(sine(2, len(base)))
            if not sin > 0:
                return
            data = [tuple(arb_of(v) for v in row) for row in points]
            for _, perm in self._maps:
                a, b, c = (data[perm[i]] for i in (first,second,third))
                ex = sub(b,a)
                ez = scale(cross(ex,sub(c,a)), 1/sin)
                ey = cross(ez,ex)
                image = [tuple(dot(sub(data[perm[v]],a),axis) for axis in (ex,ey,ez))
                         for v in range(self.n)]
                yield image
                yield [(x,y,-z) for x,y,z in image]

    def realizations(self):
        """Order by interior vertex count, stable within each count."""
        return sorted(self._items, key=lambda r:len(r['interior_vertices']))
