"""Local certification at a terminal box of an interval search.

The search has already fixed a labelled face and enclosed all other coordinates.
Every row below is a necessary identity for that placement. A floating-point
pivot choice and algebraic recognition are hints only. Arb outward enclosures
justify exclusions and uniqueness. Exact verification supplies existence.
"""

import math
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat, fmpq_poly

from srp.exact.algebraic import (
    A,
    arb_of,
    chord,
    cosine,
    cross,
    det,
    norm,
    propose,
    sine,
    sub,
)

UNKNOWN = ("UNKNOWN", None)
EMPTY = ("EMPTY", None)


def _triple(p, rule):
    i, j, a, b, c = rule
    return (
        [p[b + d] - p[a + d] for d in range(3)],
        [p[c + d] - p[a + d] for d in range(3)],
        [p[i + d] + p[j + d] - 2 * p[a + d] for d in range(3)],
    )


def _gradient(rule, u, v, w):
    i, j, a, b, c = rule
    g, h, k = cross(v, w), cross(w, u), cross(u, v)
    for d in range(3):
        yield b + d, g[d]
        yield c + d, h[d]
        yield i + d, k[d]
        yield j + d, k[d]
        yield a + d, -g[d] - h[d] - 2 * k[d]


def _propose(ball, degree, bits):
    """A small algebraic guess cannot by itself close any branch."""
    text = ball.str(ctx.prec * 30103 // 100000 + 16, more=True)
    value = propose(text, ctx.prec, degree, bits)
    if value is not None and value.degree() <= degree and arb_of(value).overlaps(ball):
        return value
    return None


def _recover(x, axis, y_scale, degree, bits, known):
    if x.contains(0):
        return A(0)
    sign = -1 if x < 0 else 1
    y = -x if sign < 0 else x
    key = float(y.mid())
    if key in known and y.overlaps(arb_of(known[key])):
        v = known[key]
        return -v if sign < 0 else v

    # A regular base introduces a sine in y. Heights can be simple square
    # roots over the in-plane field. Try low degrees before larger guesses.
    for d in (4, degree):
        v = _propose(y, d, bits)
        if v is None and axis == 1 and y_scale != 1:
            q = _propose(y / arb_of(y_scale), d, bits)
            if q is not None:
                v = q * y_scale
        if v is None and axis == 2:
            q = _propose(y * y, d, bits)
            if q is not None and q.sign() > 0:
                v = q.sqrt()
        if v is not None and y.overlaps(arb_of(v)):
            known[key] = v
            return -v if sign < 0 else v
    return None


@dataclass(frozen=True)
class Enclosure:
    """A contracted Cartesian box and the equations chosen for uniqueness tests."""

    points: list
    free: list
    rows: list


class Isolator:
    """Local classifier tied to one set of exact, fixed base vertices.

    refine(points, images) contracts a signed-hinge terminal at the caller's
    precision. The resulting enclosure can support a symmetry-based witness.
    classify(box) accepts pairs of finite binary64 bounds for each (v,axis).
    ROOT means every admissible solution of the box must equal the returned
    placement and this placement satisfies every face chord. A cached neighborhood may
    straddle several boxes. Admissibility and map equivalences belong to the
    caller. UNKNOWN requires more walk refinement or an OPEN result.
    """

    def __init__(self, faces, fixed_dict):
        self.fixed = {
            v: tuple(t if isinstance(t, A) else A(t) for t in xyz) for v, xyz in fixed_dict.items()
        }
        self.size = max(max(f) for f in faces) + 1
        self.free = [v for v in range(self.size) if v not in self.fixed]
        self.n = 3 * len(self.free)
        # Full vectors have all free points first, then fixed points. Each
        # equation uses offsets into the same full vector.
        self.index = {v: 3 * i for i, v in enumerate(self.free + list(self.fixed))}
        self.scale = sine(2, len(self.fixed))
        self._folded_boxes = []
        self.triangles = all(len(f) == 3 for f in faces)
        self.collision_exclusions = 0
        self._cache = []
        self._fields = {}
        self._images = []
        self._constants = {}
        self.chords = []
        self.linear = []
        seen = set()
        for face in faces:
            m = len(face)
            for i, j in combinations(range(m), 2):
                a, b = sorted((face[i], face[j]))
                step = min(j - i, m - j + i)
                key = a, b, 0 if step == 1 else m, step
                if key not in seen:
                    seen.add(key)
                    self.chords.append((a, b, chord(m, j - i)))
            # Coplanar face constraints cannot be linearized using chords
            # alone. The affine identity for consecutive edges repairs this.
            q = 1 + 2 * cosine(2, m)
            for i in range(m - 3):
                u, v, w, t = [self.index[a] for a in face[i : i + 4]]
                if min(u, v, w, t) < self.n:
                    for j in range(3):
                        self.linear.append((u + j, v + j, w + j, t + j, q))
        self.distances = [
            (self.index[a], self.index[b], q)
            for a, b, q in self.chords
            if a not in self.fixed or b not in self.fixed
        ]
        adj = [set() for _ in range(self.size)]
        for a, b, q in self.chords:
            if q == 1:
                adj[a].add(b)
                adj[b].add(a)
        # Any three common unit neighbors of distinct labels i,j lie
        # together with (i+j)/2 in the perpendicular bisector plane.
        self.rules = [
            tuple(self.index[v] for v in (i, j, *triple))
            for i, j in combinations(range(self.size), 2)
            for triple in combinations(sorted(adj[i] & adj[j]), 3)
        ]

    def _data(self):
        if ctx.prec not in self._constants:
            values = {}

            def of(q):
                if id(q) not in values:
                    values[id(q)] = arb_of(q)
                return values[id(q)]

            self._constants[ctx.prec] = (
                [of(x) for xyz in self.fixed.values() for x in xyz],
                [(a, b, of(q)) for a, b, q in self.distances],
                [(a, b, c, d, of(q)) for a, b, c, d, q in self.linear],
            )
        return self._constants[ctx.prec]

    def _selection(self, x):
        # Pivoting chooses a square subsystem. A poor choice can only cost
        # speed or lead to UNKNOWN. Every certification uses Arb afresh.
        n = self.n
        count = len(self.linear) + len(self.distances) + len(self.rules)
        if count == n:
            return list(range(n))  # A triangulation is already square.
        if count < n:
            return None
        import numpy as np

        center = [float(v.mid()) for v in x]
        # On Apple silicon matmul can flag overflow, invalid and division
        # by zero even for finite projections. Check the actual norms and
        # projections and decline the pivot if either is nonfinite.
        with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
            p = center + [float(x) for xyz in self.fixed.values() for x in xyz]
            rows = np.zeros((count, 3 * self.size))
            for i, (a, b, _) in enumerate(self.distances):
                for j in range(3):
                    rows[i, a + j] = p[a + j] - p[b + j]
                    rows[i, b + j] = -rows[i, a + j]
            for i, (a, b, c, d, q) in enumerate(self.linear, len(self.distances)):
                rows[i, a], rows[i, d] = -1, 1
                rows[i, b], rows[i, c] = float(q), -float(q)
            for i, rule in enumerate(self.rules, len(self.distances) + len(self.linear)):
                for col, value in _gradient(rule, *_triple(p, rule)):
                    rows[i, col] = value
            # At each step select the row of largest residual norm.
            rows = rows[:, :n].copy()
            order = []
            for _ in range(n):
                lengths = np.einsum("ij,ij->i", rows, rows)
                i = int(lengths.argmax())
                if not 0 < lengths[i] < math.inf:
                    return None
                order.append(i)
                u = rows[i] / math.sqrt(lengths[i])
                projection = rows @ u
                if not np.isfinite(projection).all():
                    return None
                rows -= np.outer(projection, u)
                rows[i] = 0
            return sorted(order)

    def _excluded(self, x):
        fixed, dist, linear = self._data()
        p = x + fixed
        for a, b, c, d, q in linear:
            if not (p[d] - p[a] + q * (p[b] - p[c])).contains(0):
                return True
        for rule in self.rules:
            if not det(*_triple(p, rule)).contains(0):
                return True
        for a, b, q in dist:
            v = [p[a + j] - p[b + j] for j in range(3)]
            if not (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).overlaps(q):
                return True
        return False

    def _system(self, center, choice, delta=None):
        fixed, dist, linear = self._data()
        p = center + fixed
        J = arb_mat(self.n, self.n)
        rhs = []
        for row, i in enumerate(choice):
            if i < len(dist):
                a, b, q = dist[i]
                residual = q
                for j in range(3):
                    d = p[a + j] - p[b + j]
                    if a < self.n:
                        J[row, a + j] = d
                    if b < self.n:
                        J[row, b + j] = -d
                    if delta is not None:
                        t = delta[a + j] - delta[b + j]
                        residual -= d * d + (t * t).nonnegative_part()
                if delta is not None:
                    rhs.append(residual / 2)
            elif i < len(dist) + len(linear):
                a, b, c, d, q = linear[i - len(dist)]
                for col, coef in ((a, -1), (b, q), (c, -q), (d, 1)):
                    if col < self.n:
                        J[row, col] = coef
                if delta is not None:
                    rhs.append(p[a] - p[d] + q * (p[c] - p[b]))
            else:
                rule = self.rules[i - len(dist) - len(linear)]
                u, v, w = _triple(p, rule)
                for col, value in _gradient(rule, u, v, w):
                    if col < self.n:
                        J[row, col] = value
                if delta is not None:
                    a, b, c = _triple(delta, rule)
                    rhs.append(
                        -det(u, v, w) - det(a, b, w) - det(a, v, c) - det(u, b, c) - det(a, b, c)
                    )
        return J, rhs

    def _contract(self, x, choice):
        # For any root m+t, J(m)t = -F(m)-Q(t) exactly. Q vanishes on
        # linear equations, is half a squared norm on each chord row and
        # includes the cubic determinant term on a bisector row.
        # A validated linear solve thus encloses every possible correction.
        center = [v.mid() for v in x]
        delta = [v - c for v, c in zip(x, center)] + [arb(0)] * (3 * len(self.fixed))
        J, rhs = self._system(center, choice, delta)
        t = J.solve(arb_mat(self.n, 1, rhs)).entries()
        result = []
        for v, m, s in zip(x, center, t):
            w = m + s
            if not w.is_finite():
                raise ArithmeticError("nonfinite correction")
            if not v.overlaps(w):
                return None
            result.append(v.intersection(w))
        return result

    def _proposal(self, x, degree, bits):
        known = {}
        points = [self.fixed.get(i) for i in range(self.size)]
        for v in self.free:
            off = self.index[v]
            xyz = tuple(_recover(x[off + j], j, self.scale, degree, bits, known) for j in range(3))
            if any(z is None for z in xyz):
                return None
            points[v] = xyz
        from srp.exact.field import coordinates

        field = coordinates(points, len(self.fixed))
        distance = field.distance if field else lambda i, j: norm(sub(points[i], points[j]))
        if not all(distance(a, b) == q for a, b, q in self.chords):
            return None
        if field:
            self._fields[id(points)] = (points, field)
        # A collapsed candidate need not satisfy a bisector row. It must
        # satisfy all rows used in the uniqueness argument before rejection.
        xyz = [x for i in self.index for x in points[i]]
        for rule in self.rules:
            i, j = rule[:2]
            if xyz[i : i + 3] == xyz[j : j + 3] and det(*_triple(xyz, rule)):
                return None
        return points

    def field_of(self, points):
        """Return the exact number field used to check these points, if available."""
        return self._fields.get(id(points), (None, None))[1]

    def register(self, images):
        """Remember images of a verified placement for later uniqueness tests."""
        seen = set()
        for image in images:
            vals = [value for v in self.free for value in image[v]]
            key = tuple(round(float(z), 10) for z in vals)
            if key not in seen:
                self._images.append(vals)
                seen.add(key)

    def _isolate(self, x, choice, points, vals=None):
        # The interval Jacobian contains the mean Jacobian on each segment
        # joining the candidate to a possible root. Invertibility of the
        # entire interval matrix therefore proves uniqueness.
        if vals is None:
            vals = [arb_of(z) for v in self.free for z in points[v]]
        center = [float(z.mid()) for z in vals]
        for r in (0.002, 0.00005, 0.0):
            if r:
                lo, hi = [v - r for v in center], [v + r for v in center]
                outer = [arb(a).union(arb(b)) for a, b in zip(lo, hi)]
                if not all(o.contains(y) and o.contains(z) for o, y, z in zip(outer, x, vals)):
                    continue
            else:
                outer = [a.union(b) for a, b in zip(x, vals)]
            J, _ = self._system(outer, choice)
            try:
                if not all(entry.is_finite() for entry in J.inv().entries()):
                    continue
            except ZeroDivisionError:
                continue
            if r:
                self._cache.append((lo, hi, points, outer))
            return True
        return False

    def refine(self, points, images):
        """Narrow a developed hinge box, retaining every possible solution.

        A previously certified image can account for the entire box if the
        interval Jacobian proves uniqueness. Otherwise return the tightened
        enclosure and its chosen equations for an independent existence test.
        """
        x = [z for v in self.free for z in points[v]]
        if not x or not all(z.is_finite() for z in x):
            return UNKNOWN
        for _, _, placement, region in self._cache:
            if placement is None and all(a.contains(b) for a, b in zip(region, x)):
                return "EQUIVALENT", None
        if self._excluded(x):
            return EMPTY
        choice = self._selection(x)
        if choice is None:
            return UNKNOWN
        for _ in range(5):
            for image in images:
                if all(a.overlaps(b) for a, b in zip(x, image)) and self._isolate(
                    x, choice, None, image
                ):
                    return "EQUIVALENT", None
            prev = max(a.rad() for a in x)
            if prev < 1e-12:
                break
            x = self._contract(x, choice)
            if x is None or self._excluded(x):
                return EMPTY
            if max(a.rad() for a in x) >= prev * 0.98:
                break
        tightened = points[:]
        for i, v in enumerate(self.free):
            tightened[v] = tuple(x[3 * i : 3 * i + 3])
        return "REFINED", Enclosure(tightened, x, choice)

    def certify_image(self, box, image):
        """Test uniqueness in the original variables against a proved witness."""
        return self._isolate(box.free, box.rows, None, image)

    def unique_image(self, box, images):
        """Certify uniqueness against a previously proved witness in the same frame."""
        x = box.free
        for y in images:
            if not all(a.overlaps(b) for a, b in zip(x, y)):
                continue
            # Direct interval elimination can fail on a regular family.
            # Every segment from the witness to a possible root stays in
            # this hull. Its mean Jacobian A lies in J. A strict bound
            # ||I - C A||_inf < 1 makes A invertible for every such segment.
            hull = [a.union(b) for a, b in zip(x, y)]
            jac, _ = self._system(hull, box.rows)
            mid = arb_mat(self.n, self.n, [t.mid() for t in jac.entries()])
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

    def classify(self, box):
        bounds = [pair for v in self.free for pair in box[v]]
        if self.n == 0 or len(bounds) != self.n:
            return UNKNOWN
        if any(not (math.isfinite(a) and math.isfinite(b) and a <= b) for a, b in bounds):
            return UNKNOWN
        for lo, hi, points, _ in self._cache:
            if all(a <= c <= d <= b for a, b, (c, d) in zip(lo, hi, bounds)):
                return ("EQUIVALENT", None) if points is None else ("ROOT", points)
        for region in self._folded_boxes:
            if all(a <= c and d <= b for (a, b), (c, d) in zip(region, bounds)):
                self.collision_exclusions += 1
                return EMPTY
        result = self._regular(bounds)
        if (
            result == UNKNOWN
            and self.triangles
            and self.rules
            and max(b - a for a, b in bounds) < 0.001
        ):
            # Sibling cells often approach the same singularity. Certify
            # an enlarged neighborhood first, then try the original box.
            for region in ([(a - 1e-5, b + 1e-5) for a, b in bounds], bounds):
                try:
                    with ctx.workprec(144):
                        if _forced_collision(self, region):
                            self._folded_boxes.append(region)
                            self.collision_exclusions += 1
                            return EMPTY
                except ArithmeticError:
                    pass
        return result

    def _regular(self, bounds):
        try:
            with ctx.workprec(112):
                x = [arb(float(a)).union(arb(float(b))) for a, b in bounds]
                if self._excluded(x):
                    return EMPTY
                choice = self._selection(x)
                if choice is None:
                    return UNKNOWN
                for _ in range(6):
                    prev = max(v.rad() for v in x)
                    x = self._contract(x, choice)
                    if x is None or self._excluded(x):
                        return EMPTY
                    for _, _, points, outer in self._cache:
                        if all(o.contains(v) for o, v in zip(outer, x)):
                            return ("EQUIVALENT", None) if points is None else ("ROOT", points)
                    if self._images:
                        for vals in self._images:
                            if all(z.overlaps(y) for z, y in zip(x, vals)) and self._isolate(
                                x, choice, None, vals
                            ):
                                return "EQUIVALENT", None
                    radius = max(v.rad() for v in x)
                    if radius < 1e-15:
                        break
                    if radius >= prev * 0.98:
                        return UNKNOWN
                else:
                    return UNKNOWN
            for prec, target, degree, bits in (
                (320, 240, 10, 32),
                (768, 600, 16, 64),
                (2400, 2220, 16, 124),
            ):
                with ctx.workprec(prec):
                    for _ in range(6):
                        x = self._contract(x, choice)
                        if x is None or self._excluded(x):
                            return EMPTY
                        if max(v.rad() for v in x) < arb(2) ** (-target):
                            points = self._proposal(x, degree, bits)
                            if points is not None and self._isolate(x, choice, points):
                                return "ROOT", points
                            break
        except ArithmeticError:
            return UNKNOWN
        return UNKNOWN


# Singular triangular maps. A proposed rational collision becomes a proof only
# after the Jacobian or Taylor argument excludes every distinct lift.
# In coordinates x, y/sqrt(3), z/sqrt(6) squared length uses these weights.
WEIGHTS = (1, 3, 6)


def _pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(matrix.ncols()) if reduced[i, j]) for i in range(rank)]


def _evaluate(coefficients, t):
    y = arb(0)
    for c in reversed(coefficients):
        y = y * t + arb(c)
    return y


def _weighted_system(model, p, with_jacobian):
    values, rows = [], []
    for u, v, _ in model.distances:
        r = [0] * model.n
        total = -1
        for j, weight in enumerate(WEIGHTS):
            d = p[u + j] - p[v + j]
            total += d * d * weight
            if with_jacobian:
                if u < model.n:
                    r[u + j] = 2 * weight * d
                if v < model.n:
                    r[v + j] = -2 * weight * d
        values.append(total)
        rows.append(r)
    for rule in model.rules:
        triple = _triple(p, rule)
        values.append(det(*triple))
        r = [0] * model.n
        if with_jacobian:
            for j, value in _gradient(rule, *triple):
                if j < model.n:
                    r[j] = value
        rows.append(r)
    return values, rows


def _rational(x):
    q = Fraction(float(x.mid())).limit_denominator(48)
    return fmpq(q.numerator, q.denominator)


def _forced_collision(model, bounds):
    """Prove every possible point of this box violates distinctness."""
    scales = [arb(w).sqrt() for w in WEIGHTS]
    box = [arb(float(a)).union(arb(float(b))) / scales[i % 3] for i, (a, b) in enumerate(bounds)]
    p = [_rational(x) for x in box]
    # The fixed face is part of the gauge, so its transformation must be
    # exact. Do not silently round a different coordinate frame.
    for xyz in model.fixed.values():
        for x, w in zip(xyz, WEIGHTS):
            z = _rational(arb(float(x)) / arb(w).sqrt())
            if A(Fraction(int(z.p), int(z.q))) * A(w).sqrt() != x:
                return False
            p.append(z)
            box.append(arb(z))
    if len({tuple(p[i : i + 3]) for i in range(0, len(p), 3)}) == model.size:
        return False
    values, jac = _weighted_system(model, p, True)
    if any(values):
        return False
    J = fmpq_mat(jac)
    cols = _pivots(J)
    if len(cols) < model.n - 1:
        return False
    rows = _pivots(J.transpose())
    hull = [b.union(arb(a)) for b, a in zip(box, p)]
    _, derivative = _weighted_system(model, hull, True)
    # If all coordinates are independent, or if the omitted one equals
    # its reference value, the mean derivative forces X=p.
    bound = arb_mat([[derivative[i][j] for j in cols] for i in rows]).inv()
    if not all(a.is_finite() for a in bound.entries()):
        return False
    if len(cols) == model.n:
        return True
    t = next(i for i in range(model.n) if i not in cols)
    span = box[t] - arb(p[t])
    inverse = fmpq_mat([[jac[i][j] for j in cols] for i in rows]).inv()
    y = [fmpq_poly([c]) for c in p]
    y[t] += fmpq_poly([0, 1])
    # Seek a polynomial arc y(T) with T = X_t-p_t and reduced residuals.
    # Failure of the formal arc alone is insufficient. At an incompatible
    # coefficient we also enclose the full remainder for each nonzero T.
    for k in range(1, 9):
        series, _ = _weighted_system(model, y, False)
        if any(q[j] for q in series for j in range(k)):
            return False
        correction = inverse * fmpq_mat([[-series[i][k]] for i in rows])
        if any(
            series[i][k] + sum(row[j] * correction[h, 0] for h, j in enumerate(cols))
            for i, row in enumerate(jac)
        ):
            # F(y(T))/T^k is polynomial, including at zero. If X is a
            # solution with T != 0 then Z=(X-y(T))/T^k, with Z_t=0,
            # must satisfy all rows of mean_J Z = -F(y(T))/T^k.
            rhs = [_evaluate(list(q)[k:], span) for q in series]
            region = [b.union(_evaluate(list(q), span)) for b, q in zip(box, y)]
            _, D = _weighted_system(model, region, True)
            minor = arb_mat([[D[i][j] for j in cols] for i in rows])
            z = minor.solve(arb_mat([[-rhs[i]] for i in rows])).entries()
            if any(not v.is_finite() for v in z):
                return False
            for value, row in zip(rhs, D):
                residual = value + sum(row[j] * v for j, v in zip(cols, z))
                if residual > 0 or residual < 0:
                    return True
            return False
        for h, j in enumerate(cols):
            y[j] += fmpq_poly([0] * k + [correction[h, 0]])
    return False
