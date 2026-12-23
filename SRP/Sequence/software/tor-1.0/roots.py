"""Local certification at a terminal box of one Tor walk.

The search has already fixed a labelled face and enclosed all other coordinates.
Every row below is a necessary identity for that placement. A floating-point
pivot choice and algebraic recognition are hints only. Arb outward enclosures
justify exclusions and uniqueness. Exact verification supplies existence.
"""

import ctypes as ct
import math
from itertools import combinations

import numpy as np
from flint import arb, arb_mat, ctx
from geo_lib.algebraic import A, arb_of, bind, chord, cosine, cross, det, norm, sine, sub

# Use FLINT's public allocators. No assumptions on the layout of acb or qqbar.
_ptr = ct.c_void_p
_word = ct.c_long
_alloc = bind('_acb_vec_init', [_word], _ptr)
_clear = bind('_acb_vec_clear', [_ptr, _word])
_acb_set = bind('acb_set_arb', [_ptr, _ptr])
_set_string = bind('arb_set_str', [_ptr, ct.c_char_p, _word], ct.c_int)
_guess = bind('qqbar_guess', [_ptr, _ptr, _word, _word, ct.c_int, _word], ct.c_int)
_real = bind('qqbar_is_real', [_ptr], ct.c_int)

UNKNOWN = ('UNKNOWN', None)
EMPTY = ('EMPTY', None)


def _triple(p, rule):
    i, j, a, b, c = rule
    return ([p[b+d] - p[a+d] for d in range(3)],
            [p[c+d] - p[a+d] for d in range(3)],
            [p[i+d] + p[j+d] - 2*p[a+d] for d in range(3)])


def _gradient(rule, u, v, w):
    i, j, a, b, c = rule
    g, h, k = cross(v, w), cross(w, u), cross(u, v)
    for d in range(3):
        yield b+d, g[d]
        yield c+d, h[d]
        yield i+d, k[d]
        yield j+d, k[d]
        yield a+d, -g[d] - h[d] - 2*k[d]


def _propose(ball, degree, bits):
    """A small algebraic guess cannot by itself close any branch."""
    from geo_lib.algebraic import ball_alloc, ball_clear
    raw, z = ball_alloc(1), _alloc(1)
    try:
        text = ball.str(ctx.prec * 30103 // 100000 + 16, more=True).encode('ascii')
        if _set_string(raw, text, ctx.prec):
            return None
        _acb_set(z, raw)
        value = A()
        if _guess(value.p, z, degree, bits, 0, ctx.prec) and _real(value.p):
            if value.degree() <= degree and arb_of(value).overlaps(ball):
                return value
    finally:
        _clear(z, 1)
        ball_clear(raw, 1)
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


class Isolator:
    """Local classifier tied to one set of exact, fixed base vertices.

    classify(box) accepts pairs of finite binary64 bounds for each (v,axis).
    ROOT means every admissible solution of the box must equal the returned
    placement and this placement satisfies every face chord. A cached neighborhood may
    straddle several boxes. Admissibility and map equivalences belong to the
    caller. UNKNOWN requires more walk refinement or an OPEN result.
    """

    def __init__(self, faces, fixed_dict):
        self.fixed = {v: tuple(t if isinstance(t, A) else A(t) for t in xyz)
                      for v, xyz in fixed_dict.items()}
        self.size = max(max(f) for f in faces) + 1
        self.free = [v for v in range(self.size) if v not in self.fixed]
        self.n = 3 * len(self.free)
        # Full vectors have all free points first, then fixed points. Each
        # equation uses offsets into the same full vector.
        self.index = {v: 3*i for i, v in enumerate(self.free + list(self.fixed))}
        self.scale = sine(2, len(self.fixed))
        self.cache = []
        self.fields = {}
        self.images = []
        self.collision_exclusions = 0
        self._folded_boxes = []
        self.triangles = all(len(f) == 3 for f in faces)
        self._constants = {}
        self.chords = []
        self.linear = []
        seen = set()
        for face in faces:
            m = len(face)
            for i, j in combinations(range(m), 2):
                a, b = sorted((face[i], face[j]))
                step = min(j-i, m-j+i)
                key = a, b, 0 if step == 1 else m, step
                if key not in seen:
                    seen.add(key)
                    self.chords.append((a, b, chord(m, j-i)))
            # Coplanar face constraints cannot be linearized using chords
            # alone. The affine identity for consecutive edges repairs this.
            q = 1 + 2 * cosine(2, m)
            for i in range(m - 3):
                u, v, w, t = [self.index[a] for a in face[i:i+4]]
                if min(u, v, w, t) < self.n:
                    for j in range(3):
                        self.linear.append((u+j, v+j, w+j, t+j, q))
        self.distances = [(self.index[a], self.index[b], q)
                          for a, b, q in self.chords
                          if a not in self.fixed or b not in self.fixed]
        adj = [set() for _ in range(self.size)]
        for a, b, q in self.chords:
            if q == 1:
                adj[a].add(b)
                adj[b].add(a)
        # Any three common unit neighbors of distinct labels i,j lie
        # together with (i+j)/2 in the perpendicular bisector plane.
        self.rules = [tuple(self.index[v] for v in (i, j, *triple))
                      for i, j in combinations(range(self.size), 2)
                      for triple in combinations(sorted(adj[i] & adj[j]), 3)]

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
                [(a, b, c, d, of(q)) for a, b, c, d, q in self.linear])
        return self._constants[ctx.prec]

    def _selection(self, center):
        # Pivoting chooses a square subsystem. A poor choice can only cost
        # speed or lead to UNKNOWN. Every certification uses Arb afresh.
        n = self.n
        count = len(self.linear) + len(self.distances) + len(self.rules)
        if count == n:
            return list(range(n))  # A triangulation is already square.
        if count < n:
            return None
        p = center + [float(x) for xyz in self.fixed.values() for x in xyz]
        rows = np.zeros((count, 3*self.size))
        for i, (a, b, _) in enumerate(self.distances):
            for j in range(3):
                rows[i, a+j] = p[a+j] - p[b+j]
                rows[i, b+j] = -rows[i, a+j]
        for i, (a, b, c, d, q) in enumerate(self.linear, len(self.distances)):
            rows[i, a], rows[i, d] = -1, 1
            rows[i, b], rows[i, c] = float(q), -float(q)
        for i, rule in enumerate(self.rules, len(self.distances) + len(self.linear)):
            for col, value in _gradient(rule, *_triple(p, rule)):
                rows[i, col] = value
        # Greedy row pivoting by residual norm avoids a heavy scipy import
        # in workers that may only see a few positive cases.
        rows = rows[:, :n].copy()
        order = []
        for _ in range(n):
            lengths = np.einsum('ij,ij->i', rows, rows)
            i = int(lengths.argmax())
            if not lengths[i] > 0:
                return None
            order.append(i)
            u = rows[i] / math.sqrt(lengths[i])
            rows -= np.outer(rows @ u, u)
            rows[i] = 0
        return sorted(order)

    def _excluded(self, x):
        fixed, dist, linear = self._data()
        p = x + fixed
        for a, b, c, d, q in linear:
            if not (p[d] - p[a] + q*(p[b]-p[c])).contains(0):
                return True
        for rule in self.rules:
            if not det(*_triple(p, rule)).contains(0):
                return True
        for a, b, q in dist:
            v = [p[a+j] - p[b+j] for j in range(3)]
            if not (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]).overlaps(q):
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
                    d = p[a+j] - p[b+j]
                    if a < self.n:
                        J[row, a+j] = d
                    if b < self.n:
                        J[row, b+j] = -d
                    if delta is not None:
                        t = delta[a+j] - delta[b+j]
                        residual -= d*d + (t*t).nonnegative_part()
                if delta is not None:
                    rhs.append(residual/2)
            elif i < len(dist) + len(linear):
                a, b, c, d, q = linear[i-len(dist)]
                for col, coef in ((a, -1), (b, q), (c, -q), (d, 1)):
                    if col < self.n:
                        J[row, col] = coef
                if delta is not None:
                    rhs.append(p[a]-p[d] + q*(p[c]-p[b]))
            else:
                rule = self.rules[i-len(dist)-len(linear)]
                u, v, w = _triple(p, rule)
                for col, value in _gradient(rule, u, v, w):
                    if col < self.n:
                        J[row, col] = value
                if delta is not None:
                    a, b, c = _triple(delta, rule)
                    rhs.append(-det(u,v,w) - det(a,b,w) - det(a,v,c)
                               - det(u,b,c) - det(a,b,c))
        return J, rhs

    def _contract(self, x, choice):
        # For any root m+t, J(m)t = -F(m)-Q(t) exactly. Q vanishes on
        # linear equations, is half a squared norm on each chord row and
        # includes the cubic determinant term on a bisector row.
        # A validated linear solve thus encloses every possible correction.
        center = [v.mid() for v in x]
        delta = [v-c for v, c in zip(x, center)] + [arb(0)]*(3*len(self.fixed))
        J, rhs = self._system(center, choice, delta)
        t = J.solve(arb_mat(self.n, 1, rhs)).entries()
        result = []
        for v, m, s in zip(x, center, t):
            w = m + s
            if not w.is_finite():
                raise ArithmeticError('nonfinite correction')
            if not v.overlaps(w):
                return None
            result.append(v.intersection(w))
        return result

    def _proposal(self, x, degree, bits):
        known = {}
        points = [self.fixed.get(i) for i in range(self.size)]
        for v in self.free:
            off = self.index[v]
            xyz = tuple(_recover(x[off+j], j, self.scale, degree, bits, known)
                        for j in range(3))
            if any(z is None for z in xyz):
                return None
            points[v] = xyz
        from geo_lib.field import coordinates
        field = coordinates(points, len(self.fixed))
        distance = field.distance if field else lambda i,j: norm(sub(points[i],points[j]))
        if not all(distance(a,b)==q for a,b,q in self.chords):
            return None
        if field:
            self.fields[id(points)] = (points,field)
        # A collapsed candidate need not satisfy a bisector row. It must
        # satisfy all rows used in the uniqueness argument before rejection.
        xyz = [x for i in self.index for x in points[i]]
        for rule in self.rules:
            i, j = rule[:2]
            if xyz[i:i+3] == xyz[j:j+3] and det(*_triple(xyz, rule)):
                return None
        return points

    def register(self, images):
        seen = set()
        for image in images:
            vals = [value for v in self.free for value in image[v]]
            key = tuple(round(float(z),10) for z in vals)
            if key not in seen:
                self.images.append(vals)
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
                lo, hi = [v-r for v in center], [v+r for v in center]
                outer = [arb(a).union(arb(b)) for a, b in zip(lo, hi)]
                if not all(o.contains(y) and o.contains(z)
                           for o, y, z in zip(outer, x, vals)):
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
                self.cache.append((lo, hi, points, outer))
            return True
        return False

    def classify(self, box):
        bounds = [pair for v in self.free for pair in box[v]]
        if self.n == 0 or len(bounds) != self.n:
            return UNKNOWN
        for lo, hi, points, _ in self.cache:
            if all(a <= c <= d <= b for a, b, (c, d) in zip(lo, hi, bounds)):
                return ('EQUIVALENT',None) if points is None else ('ROOT',points)
        if any(not (math.isfinite(a) and math.isfinite(b) and a <= b)
               for a, b in bounds):
            return UNKNOWN
        for region in self._folded_boxes:
            if all(a <= c and d <= b for (a,b), (c,d) in zip(region, bounds)):
                self.collision_exclusions += 1
                return EMPTY
        result = self._regular(bounds)
        if (result == UNKNOWN and self.triangles and self.rules and
                max(b-a for a,b in bounds) < 0.001):
            from root_lib.collision import prove
            # Sibling cells often approach the same singularity. Certify
            # an enlarged neighborhood first, then try the original box.
            for region in ([(a-1e-5,b+1e-5) for a,b in bounds], bounds):
                try:
                    with ctx.workprec(144):
                        if prove(self, region):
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
                choice = self._selection([float(v.mid()) for v in x])
                if choice is None:
                    return UNKNOWN
                for _ in range(6):
                    prev = max(v.rad() for v in x)
                    x = self._contract(x, choice)
                    if x is None or self._excluded(x):
                        return EMPTY
                    for _, _, points, outer in self.cache:
                        if all(o.contains(v) for o, v in zip(outer, x)):
                            return ('EQUIVALENT',None) if points is None else ('ROOT',points)
                    if self.images:
                        for vals in self.images:
                            if (all(z.overlaps(y) for z,y in zip(x,vals)) and
                                    self._isolate(x,choice,None,vals)):
                                return 'EQUIVALENT',None
                    radius = max(v.rad() for v in x)
                    if radius < 1e-15:
                        break
                    if radius >= prev * 0.98:
                        return UNKNOWN
                else:
                    return UNKNOWN
            for prec, target, degree, bits in ((320, 240, 10, 32), (768, 600, 16, 64),
                                              (2400, 2220, 16, 124)):
                with ctx.workprec(prec):
                    for _ in range(6):
                        x = self._contract(x, choice)
                        if x is None or self._excluded(x):
                            return EMPTY
                        if max(v.rad() for v in x) < arb(2)**(-target):
                            points = self._proposal(x, degree, bits)
                            if points is not None and self._isolate(x, choice, points):
                                return 'ROOT', points
                            break
        except (ArithmeticError, np.linalg.LinAlgError):
            return UNKNOWN
        return UNKNOWN
