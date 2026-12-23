"""Equal-edge fold constructions for a marked regular polygon."""

from collections import Counter
from flint import arb
from caps import (
    cap_edge_fits,
    dot,
    neg,
    minus,
    compatible,
    allowed,
    chain,
    link_crosses,
    layers,
    cap_possible,
    deep_cap_possible,
    cycle_closes,
    transfer,
    tips,
    cos,
    links,
    pi,
    raymatch,
)


def square(x):
    if not x.is_finite():
        raise ArithmeticError("nonfinite square input")
    return (x * x).nonnegative_part()


class Fold:
    """Transport unit edge rays around a base with square and triangle neighbours."""

    def __init__(self, n):
        self.n = n
        self.C, self.S = (2 * pi / n).cos(), (2 * pi / n).sin()
        # Allowed connector sizes for the ordered pair of edge neighbours.
        self.turns = {}
        for word in links:
            for seq in (word, word[::-1]):
                for i, side in enumerate(seq):
                    if side != n:
                        continue
                    others = seq[i + 1 :] + seq[:i]
                    if len(others) not in (2, 3):
                        raise ValueError("unsupported base degree")
                    self.turns.setdefault((others[0], others[-1]), set()).add(
                        others[1] if len(others) == 3 else 0
                    )
        self.sizes = sorted(set(v for pair in self.turns for v in pair))
        self.c = {k: cos[k] for k in self.sizes}
        self.s = {k: (1 - self.c[k] ** 2).sqrt() for k in self.sizes}
        self.c[3], self.s[3] = arb(1) / 2, arb(3).sqrt() / 2
        if 4 in self.c:
            self.c[4], self.s[4] = arb(0), arb(1)
        self.frames = []
        for i in range(n):
            a = (2 * i + 1) * pi / n
            self.frames.append(
                ((-a.sin(), a.cos(), arb(0)), (a.cos(), a.sin(), arb(0)))
            )

    def state(self, i, p, x, z):
        unit = arb(-1).union(arb(1))
        x, z = x.intersection(unit), z.intersection(unit)
        for _ in range(2):
            if x > 0 or x < 0:
                root = (1 - square(z)).nonnegative_part().sqrt()
                x = x.intersection(root if x > 0 else -root)
            if z > 0 or z < 0:
                root = (1 - square(x)).nonnegative_part().sqrt()
                z = z.intersection(root if z > 0 else -root)
        if not x.is_finite() or not z.is_finite():
            raise ArithmeticError("nonfinite state enclosure")
        t, n = self.frames[i % self.n]
        cp, sp = self.c[p], self.s[p]
        transverse = (sp * x * n[0], sp * x * n[1], sp * z)
        start = tuple(transverse[j] + cp * t[j] for j in range(3))
        end = tuple(transverse[j] - cp * t[j] for j in range(3))
        return p, x, z, start, end

    def _roots(self, state, q, r):
        p, x, z = state[:3]
        cp, sp, cq, sq = self.c[p], self.s[p], self.c[q], self.s[q]
        a, b = sq * (sp * x * self.C - cp * self.S), sq * sp * z
        d = self.c[r] + cq * (sp * x * self.S + cp * self.C)
        # norm is the squared length of the circle-line normal. The
        # minimum of the concave quadratic on [-1,1] occurs at an endpoint.
        lower = square(sq) * square(sp * self.C - abs(cp) * self.S)
        norm = (square(a) + square(b)).intersection(lower.union(arb(2)))
        if not norm > 0:
            raise ArithmeticError("uncertain circle-line normal")
        disc = norm - square(d)
        if disc < 0:
            return []
        f = disc.nonnegative_part().sqrt() / norm
        return [
            (d * a / norm - b * f, d * b / norm + a * f),
            (d * a / norm + b * f, d * b / norm - a * f),
        ]

    def step(self, state, q, r):
        # Express the incoming enclosure as one continuous angular arc.
        # This preserves the unit-circle correlation through successive folds.
        p, x, z = state[:3]
        raw = self._roots(state, q, r)
        if len(raw) != 2 or (x.is_exact() and z.is_exact()):
            return raw
        theta0 = arb.atan2(z.mid(), x.mid())
        cx, cz = theta0.cos(), theta0.sin()
        along = cx * x + cz * z
        if not along > 0:
            return raw
        phase = theta0 + arb.atan2(cx * z - cz * x, along)
        lo, hi = phase.lower(), phase.upper()
        if not phase.is_finite() or hi - lo > 1:
            return raw
        X, Z = phase.cos(), phase.sin()
        arc = (p, X, Z)
        whole = self._roots(arc, q, r)
        if len(whole) != 2:
            return raw
        sp, sq, cp, cq = self.s[p], self.s[q], self.c[p], self.c[q]
        a = sq * (sp * X * self.C - cp * self.S)
        b = sq * sp * Z
        ends = None
        for h, (xx, zz) in enumerate(whole):
            dt = sq * sp * (-Z * self.C * xx + X * zz) + cq * sp * Z * self.S
            du = b * xx - a * zz
            if du.contains(0):
                continue
            # Nonzero du on both root sheets over the arc separates
            # the roots. A discriminant-zero boundary would force du=0.
            if ends is None:
                ends = [self._roots((p, t.cos(), t.sin()), q, r) for t in (lo, hi)]
            if any(len(v) != 2 for v in ends):
                continue
            deriv = -dt / du
            if not deriv.is_finite():
                continue
            for j, rate in enumerate((-zz * deriv, xx * deriv)):
                v0, v1 = ends[0][h][j], ends[1][h][j]
                bound = (
                    v0.union(v1)
                    if not rate.contains(0)
                    else v0 + rate * (arb(0).union(hi - lo))
                )
                coords = list(raw[h])
                coords[j] = coords[j].intersection(bound)
                raw[h] = tuple(coords)
        return raw

    def boundary(self, states, connectors):
        # Follow the outer portion of each regular face using its turn angle.
        edges = []
        sectors = []

        def arc(size, before, previous, current, count):
            for j in range(count):
                if edges:
                    sectors.append((size,) if j else before)
                ray = tuple(
                    -2 * self.c[size] * x - y for x, y in zip(current, previous)
                )
                edges.append(ray)
                previous, current = current, ray

        for i, st in enumerate(states):
            p = st[0]
            t = self.frames[i % self.n][0]
            if p >= 4:
                prior = connectors[i - 1] if i else 0
                arc(p, (prior or p, p), neg(t), st[3], p - 3)
            if i == len(connectors):
                break
            r = connectors[i]
            if r:
                nxt = states[i + 1]
                before = (p, r) if p >= 4 else (connectors[i - 1], 3, r)
                arc(r, before, neg(nxt[3]), st[4], r - 2)
        return edges, sectors

    def local(self, states, rs):
        i = len(states) - 1
        if rs[-1] and link_crosses(
            neg(self.frames[(i - 1) % self.n][0]),
            self.frames[i % self.n][0],
            states[-1][3],
            states[-2][4],
        ):
            return False
        edges, sectors = self.boundary(states, rs)
        # Only tests near the last transition can be new.
        prev = None
        for i in range(max(0, len(sectors) - 5), len(sectors)):
            l, e = neg(edges[i]), edges[i + 1]
            cur = allowed(sectors[i], dot(l, e))
            if not cur:
                return False
            if prev is not None and not compatible(
                neg(edges[i - 1]), edges[i], e, prev, cur
            ):
                return False
            prev = cur
        if len(sectors) >= 2:
            if not chain(edges, sectors):
                return False
            if not chain(
                [neg(e) for e in reversed(edges)],
                [tuple(reversed(v)) for v in reversed(sectors)],
            ):
                return False
        return True

    def half(self, states, rs, first_connector, connector_sizes, edge_sizes):
        if len(states) == 1 + self.n // 2:
            yield states, rs
            return
        prev = states[-1]
        for q in edge_sizes:
            for r in self.turns.get((prev[0], q), set()) & connector_sizes:
                if len(states) == 1 and first_connector and r != first_connector:
                    continue
                for x, z in self.step(prev, q, r):
                    path = states + [self.state(len(states), q, x, z)]
                    corners = rs + [r]
                    if self.local(path, corners):
                        yield from self.half(
                            path, corners, first_connector, connector_sizes, edge_sizes
                        )

    def joined_rings(self, case, angle):
        """Join opposite half walks at the last connector of an odd base."""
        if self.n % 2 == 0:
            raise ValueError("odd base required")
        # Partition by the least nontriangular connector, or, in its
        # absence, the least nontriangular edge face. No trivalent here.
        kind, *size = case.split("-")
        k = int(size[0]) if size else 4
        connector_sizes = (
            {3} if kind == "edge" else {3} | {v for v in self.sizes if v >= k}
        )
        edge_sizes = (
            {3} | {v for v in self.sizes if v >= k}
            if kind == "edge"
            else set(self.sizes)
        )
        seed = self.state(0, k if kind == "edge" else 3, angle.cos(), angle.sin())
        right = list(
            self.half(
                [seed], [], 3 if kind == "edge" else k, connector_sizes, edge_sizes
            )
        )
        if not right:
            return False
        for left, lr in self.half(
            [seed], [], 3 if kind == "edge" else 0, connector_sizes, edge_sizes
        ):
            # Reflect the left construction to recover actual forward frames.
            left_forward = [
                self.state(self.n - i, s[0], s[1], s[2])
                for i, s in reversed(list(enumerate(left))[1:])
            ]
            for path, rseq in right:
                a, b = path[-1], left_forward[0]
                gap = dot(a[4], b[3])
                for r in self.turns.get((a[0], b[0]), set()) & connector_sizes:
                    if not gap.overlaps(cos[r]):
                        continue
                    whole = path + left_forward + [seed, path[1]]
                    cs = rseq + [r] + lr[::-1] + rseq[:1]
                    e, s = self.boundary(whole, cs)
                    period = sum(st[0] - 3 for st in whole[: self.n]) + sum(
                        r - 2 for r in cs[: self.n]
                    )
                    e, s = e[: period + 1], s[:period]
                    assert len(e) == period + 1 and len(s) == period
                    yield whole[: self.n], cs[: self.n], e, s

    def possible(self, case, angle, check_cap=cap_possible):
        for _, __, edges, sectors in self.joined_rings(case, angle):
            i = next((i for i, s in enumerate(sectors) if len(s) == 3), None)
            if i is None:
                return True
            edges = edges[i:-1] + edges[:i] + [edges[i]]
            sectors = sectors[i:] + sectors[:i]
            if check_cap(edges, sectors):
                return True
        return False

    def adjacent(self):
        """All rooted branches beginning at the end of an equal-face run."""
        self.count = Counter()
        self.open_patterns = set()
        for p in self.sizes:
            if 0 not in self.turns.get((p, p), set()):
                continue
            # The shared outgoing ray is symmetric about the meridian of
            # the common base vertex. Reflect to take its height positive.
            x = -self.c[p] / self.s[p] * (1 + self.C) / self.S
            if not (1 - x * x) > 0:
                raise ArithmeticError("unresolved fixed fold")
            z = (1 - x * x).sqrt()
            start = [self.state(i, p, x, z) for i in (0, 1)]
            # An entirely equal collar has already been treated analytically
            # for squares. The pentagonal uniform belt must itself be tested.
            if p != 4:
                self._close_adjacent(
                    [self.state(i, p, x, z) for i in range(self.n)], [0] * (self.n - 1)
                )
            for q in self.sizes:
                if q == p:
                    continue
                for r in self.turns.get((p, q), set()) - {0}:
                    for x2, z2 in self.step(start[-1], q, r):
                        self._grow(start + [self.state(2, q, x2, z2)], [0, r])
        return {"branches": dict(self.count), "open": sorted(self.open_patterns)}

    def _grow(self, states, rs):
        if len(states) == self.n:
            self._close_adjacent(states, rs)
            return
        prev = states[-1]
        choices = [
            (q, r) for q in self.sizes for r in self.turns.get((prev[0], q), set())
        ]
        for q, r in choices:
            if r:
                roots = self.step(prev, q, r)
            else:
                fixed = -self.c[q] / self.s[q] * (1 + self.C) / self.S
                if prev[0] != q:
                    raise ArithmeticError("unsupported asymmetric trivalent corner")
                if not prev[1].overlaps(fixed):
                    continue
                roots = [(fixed, prev[2])]
            for x, z in roots:
                path = states + [self.state(len(states), q, x, z)]
                corners = rs + [r]
                if self.local(path, corners):
                    self._grow(path, corners)

    def _close_adjacent(self, states, rs):
        a, b = states[-1], states[0]
        for r in self.turns.get((a[0], b[0]), set()):
            if r == 0:
                if not (a[0] == b[0] and a[1].overlaps(b[1]) and a[2].overlaps(b[2])):
                    continue
            elif not dot(a[4], b[3]).overlaps(cos[r]):
                continue
            path = states + [b]
            corners = rs + [r]
            if not self.local(path, corners) or not self.local(
                path + states[1:2], corners + rs[:1]
            ):
                continue
            edges, sectors = self.boundary(path, corners)
            period = sum(st[0] - 3 for st in states) + sum(
                max(0, r - 2) for r in corners
            )
            edges, sectors = edges[: period + 1], sectors[:period]
            if len(edges) != period + 1 or len(sectors) != period:
                raise ArithmeticError("incomplete rim walk")
            anchor = b[0] - 4
            edges = edges[anchor:-1] + edges[:anchor] + [edges[anchor]]
            sectors = sectors[anchor:] + sectors[:anchor]
            self.count["collars"] += 1
            expected = {
                (4, 4): (self.n,),
                (4, 3): (self.n, 3),
                (3, 4): (3, self.n),
                (3, 3, 3): (3,),
            }
            for fans, spokes, rim in layers(edges, sectors):
                self.count["caps"] += 1
                sizes = tuple(st[0] for st in states)
                if (
                    4 in corners
                    or any(sizes[i] == sizes[i - 1] == 3 for i in range(self.n))
                    or any(expected.get(s) != f for s, f in zip(sectors, fans))
                ):
                    self.open_patterns.add(str((sizes, corners, fans)))


h = arb(3).sqrt() / 2
one = arb(1)


def fits(values, face, left, right):
    incoming = (left, face) if left else (face,)
    outgoing = (face, right) if right else (face,)
    return cap_edge_fits(*values, incoming, outgoing)


def options(face):
    return (0, 3, 4, 5) if face == 3 else (0, 3)


class Refine(ArithmeticError):
    pass


class TriangularRim:
    """Uniform triangular collar; coordinates are apex apothem offsets and heights."""

    def __init__(self, sides, anchor):
        self.n = sides
        self.anchor = anchor
        delta = 2 * pi / sides
        self.s, self.c = delta.sin(), delta.cos()
        self.m = (1 + self.c) / (2 * self.s)
        self.versine = {i: 1 - (i * delta).cos() for i in (2, 3)}

    def line(self, p):
        x, z = p
        r = self.m + x
        a, b = self.m - self.c * r, -z
        d = -self.s * r / 2 - one / 4
        return a, b, d, a * a + b * b

    def first(self, p):
        a, b, d, norm = self.line(p)
        if not norm > 0:
            raise Refine
        rad = 3 * norm / 4 - d * d
        if rad < 0:
            return
        root = rad.nonnegative_part().sqrt()
        for v in (root, -root):
            yield ((d * a - v * b) / norm, (d * b + v * a) / norm)

    def extend(self, p, q):
        # The previous state is itself a solution by symmetry. The other
        # intersection lies opposite it across the midpoint of the chord.
        yield p
        a, b, d, norm = self.line(q)
        if not norm > 0:
            raise Refine
        yield (2 * d * a / norm - p[0], 2 * d * b / norm - p[1])

    def dist(self, p, q, i):
        x, z = p
        y, w = q
        return (
            (x - y) * (x - y)
            + (z - w) * (z - w)
            + 2 * (self.m + x) * (self.m + y) * self.versine[i]
        )

    def edge(self, data):
        p, q, r, t = data
        g = 1 - self.dist(p, r, 2) / 2
        k = self.dist(q, t, 2) / 2 - 1
        j = (3 - 2 * g + 2 * k - self.dist(p, t, 3)) / 2
        return g, k, j - g * k

    def possible(self, phase):
        p = (h * phase.cos(), h * phase.sin())
        for q in self.first(p):
            for r in self.extend(p, q):
                for t in self.extend(q, r):
                    first_edge = self.edge((p, q, r, t))
                    for right in options(self.anchor):
                        if not fits(first_edge, self.anchor, 3, right):
                            continue
                        face = right or self.anchor
                        left = self.anchor if right else 0
                        for last in self.extend(r, t):
                            second = self.edge((q, r, t, last))
                            for end in options(face):
                                if fits(second, face, left, end):
                                    yield (p, q, r, t, last), face, end

    def unresolved(self, phase):
        for row, face, end in self.possible(phase):
            following = end or face
            left = face if end else 0
            for last in self.extend(*row[-2:]):
                third = self.edge((*row[-3:], last))
                if any(
                    fits(third, following, left, other) for other in options(following)
                ):
                    return True
        return False

    def halves(self, states):
        if len(states) == 1 + self.n // 2:
            yield states
            return
        roots = (
            self.first(states[-1]) if len(states) == 1 else self.extend(*states[-2:])
        )
        for v in roots:
            yield from self.halves(states + [v])

    def cap(self, points):
        # Directed rim edge from U_i to U_(i+1).
        edges = [
            tuple(b - a for a, b in zip(points[i], points[(i + 1) % self.n]))
            for i in range(self.n)
        ]
        opts = []
        for i in range(self.n):
            l = neg(edges[i - 1])
            r = edges[i]
            choices = []
            for f in ((3,), (4,), (5,), (3, 3), (3, 4), (4, 3), (3, 5), (5, 3)):
                if i == 1 and f != (3, self.anchor):
                    continue
                if len(f) == 1:
                    if dot(l, r).overlaps(cos[f[0]]):
                        choices.append((f, r, l))
                else:
                    rays = tips(l, r, cos[f[0]], cos[f[1]])
                    if rays is None:
                        choices.append((f, None, None))
                    else:
                        choices.extend((f, v, v) for v in rays)
            if not choices:
                return False
            opts.append(choices)
        layers = []
        for i in range(self.n):
            layer = []
            for f, _, v in opts[i]:
                possible = set()
                for k, (g, w, _) in enumerate(opts[(i + 1) % self.n]):
                    if f[-1] != g[0]:
                        continue
                    if (
                        v is None
                        or w is None
                        or raymatch(transfer(v, edges[i], f[-1]), w)
                    ):
                        possible.add(k)
                layer.append(possible)
            if not any(layer):
                return False
            layers.append(layer)
        return cycle_closes(layers)

    def full_ring_possible(self, angle):
        """Strengthen a surviving local window by imposing odd-cycle closure."""
        if self.n % 2 == 0:
            raise ValueError("odd base required")
        p = (h * angle.cos(), h * angle.sin())
        halves = list(self.halves([p]))
        for right in halves:
            for left in halves:
                x, z = right[-1]
                y, w = left[-1]
                dist = (
                    (x - y) * (x - y)
                    + (z - w) * (z - w)
                    + 2 * (self.m + x) * (self.m + y) * (1 - self.c)
                )
                if not dist.contains(1):
                    continue
                states = right + left[:0:-1]
                points = [
                    (
                        (self.m + u) * (2 * pi * i / self.n).cos(),
                        (self.m + u) * (2 * pi * i / self.n).sin(),
                        v,
                    )
                    for i, (u, v) in enumerate(states)
                ]
                if self.cap(points):
                    return True
        return False
