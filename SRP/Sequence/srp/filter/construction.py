"""Plan a one-hinge placement and compile its signed-distance equations.

After placing the base face, extend by regular panels, forced contacts and
three-sphere intersections with certified noncollinear centers. A schedule
is eligible only if one freely chosen hinge suffices to reach every vertex.
Each unrestricted three-sphere height keeps both signs in the circuit.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from flint import arb, ctx

from .certificates import fingerprint
from .lifts import completed_face_metric, edge, proper_contact_hypotheses

PAIRS = ((0, 1), (0, 2), (1, 2))


def schedules(faces):
    """Choose one best complete schedule for each seed edge."""
    faces, stars = indexed_topology(faces)
    g = Geometry(faces, stars)
    choices = {}
    for base, mask in enumerate(g.panels):
        known, prefix = g.grow(mask)
        if known == g.full:
            continue
        for hinge in g.choices(known):
            final, suffix = g.grow(known | g.panels[hinge["to_face"]])
            if final != g.full:
                continue
            steps = prefix + [hinge] + suffix
            score = g.score(base, steps)
            key = tuple(sorted(hinge["edge"]))
            if key not in choices or score < choices[key][0]:
                schedule = dict(face=base, seed_folds=[hinge["edge"]], steps=steps)
                choices[key] = (score, schedule)
    ranked = sorted(choices.values(), key=lambda item: item[0])
    return faces, [schedule for _, schedule in ranked]


def compile_metric(faces, schedule):
    """Enable exact planar completion on the alphabet contained in Q(sqrt(5))."""
    exact = all(len(f) in (3, 4, 5, 6, 10) for f in faces)
    if exact:
        known, proofs, contradiction = completed_face_metric(tuple(map(tuple, faces)))
    else:
        known, proofs, contradiction = {}, [], None
    construction = Construction(faces, schedule, known)
    construction.run()
    rows = construction.closures()
    for proof in proofs:
        v, w = proof["vertex"], proof["target"]
        key = edge(v, w)
        delta = construction.minus(construction.pos[v], construction.pos[w])
        lhs = construction.dot(delta, delta)
        rhs = construction.length(v, w)
        row = dict(lhs=lhs, rhs=rhs, kind="joining_distance")
        if key in construction.fourth:
            row.update(construction.fourth[key])
            row["kind"] = "fourth_neighbor"
        rows.append(row)
        construction.c.eq(lhs, rhs)
    if contradiction is not None:
        construction.c.positive(construction.c.zero)

    model = dict(
        faces_sha256=fingerprint(faces),
        labels=construction.labels,
        positions=[construction.pos[i] for i in range(len(construction.labels))],
        nodes=construction.c.nodes,
        assertions=list(dict.fromkeys(construction.c.assertions)),
        heights=construction.lift_inputs,
        seed_edges=construction.seed_edges,
        closures=rows,
    )
    if not exact:
        # On the general alphabet, the Gram test uses a gate for each chord.
        model["face_chord_gates"] = [
            [a, b, construction.length(a, b)] for a, b in sorted(construction.lengths)
        ]
    return model


# Oriented face cycles and vertex stars.


def indexed_topology(cycles):
    """Renumber the input once. All subsequent vertices index the oriented cycles."""
    if not isinstance(cycles, list) or any(not isinstance(f, list) for f in cycles):
        raise ValueError("Expected a list of face cycles")
    if any(type(v) is not int for face in cycles for v in face):
        raise ValueError("Use integer vertex labels")
    index = {v: i for i, v in enumerate(sorted({v for face in cycles for v in face}))}
    return topology([[index[v] for v in face] for face in cycles])


def orient(faces):
    """Check a connected closed combinatorial sphere and coherently orient its faces."""
    if not isinstance(faces, list) or any(not isinstance(f, list) for f in faces):
        raise ValueError("Expected a JSON list of face cycles")
    if not faces or any(len(f) < 3 or len(set(f)) != len(f) for f in faces):
        raise ValueError("Expected face cycles with at least three distinct vertices")
    edges = defaultdict(list)
    links = defaultdict(lambda: defaultdict(list))
    for i, f in enumerate(faces):
        for j, b in enumerate(f):
            a, c = f[j - 1], f[(j + 1) % len(f)]
            edges[tuple(sorted((a, b)))].append((i, a < b))
            links[b][a].append(c)
            links[b][c].append(a)
    if any(len(v) != 2 for v in edges.values()) or len(links) - len(edges) + len(faces) != 2:
        raise ValueError("Expected a closed spherical 2-manifold")
    for link in links.values():
        if any(len(row) != 2 for row in link.values()):
            raise ValueError("Invalid vertex link")
        seen = set()
        stack = [next(iter(link))]
        while stack:
            v = stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(link[v])
        if len(seen) != len(link):
            raise ValueError("Disconnected vertex link")
    adj = defaultdict(list)
    for (i, s), (j, t) in edges.values():
        adj[i].append((j, s == t))
        adj[j].append((i, s == t))
    flip = {0: False}
    todo = [0]
    while todo:
        i = todo.pop()
        for j, different in adj[i]:
            parity = flip[i] ^ different
            if j not in flip:
                flip[j] = parity
                todo.append(j)
            elif flip[j] != parity:
                raise ValueError("Nonorientable input")
    if len(flip) != len(faces):
        raise ValueError("Disconnected input")
    return [f[::-1] if flip[i] else f[:] for i, f in enumerate(faces)]


def topology(faces):
    faces = orient(faces)
    stars = defaultdict(dict)
    for i, f in enumerate(faces):
        for j, v in enumerate(f):
            a, b = f[(j + 1) % len(f)], f[j - 1]
            stars[v][a] = (b, i)
    ordered = {}
    for v, star in stars.items():
        a = min(star)
        pairs = []
        for _ in star:
            b, face = star[a]
            pairs.append((a, b, face))
            a = b
        if len(set(t[0] for t in pairs)) != len(star):
            raise ValueError("Vertex link does not close")
        ordered[v] = pairs
    return faces, ordered


def alternating(sizes):
    return (
        len(sizes) == 4
        and sizes[:2] == sizes[2:]
        and 2 * (sizes[0] + sizes[1]) != sizes[0] * sizes[1]
    )


# Monotone growth from a single hinge.


class Geometry:
    def __init__(self, faces, stars):
        self.n = len(set().union(*faces))
        self.full = (1 << self.n) - 1
        self.panels = [mask_of(f) for f in faces]
        self.contacts = []
        for v, star in stars.items():
            ids = [i for _, _, i in star]
            if alternating([len(faces[i]) for i in ids]) and all(
                set(faces[ids[j]]) & set(faces[ids[j + 2]]) == {v} for j in range(2)
            ):
                patch = 0
                for i in ids:
                    patch |= self.panels[i]
                for i, j in zip(ids, ids[1:] + ids[:1]):
                    self.contacts.append((v, i, j, patch, self.panels[i] | self.panels[j]))
        self.dist = {}
        edges = {}
        for i, f in enumerate(faces):
            for j, k in combinations(range(len(f)), 2):
                key = tuple(sorted((f[j], f[k])))
                gap = min(k - j, len(f) + j - k)
                self.dist.setdefault(key, (len(f), gap))
                if gap == 1:
                    edges.setdefault(key, []).append(i)
        if any(len(ids) != 2 for ids in edges.values()):
            raise ValueError("A sphere must have two incident faces at each edge")
        self.hinges = [(a, b, edge) for edge, pair in edges.items() for a, b in (pair, pair[::-1])]
        self.neighbors = [0] * self.n
        for v, w in self.dist:
            self.neighbors[v] |= 1 << w
            self.neighbors[w] |= 1 << v
        self.pivots = []
        for v, nb in enumerate(self.neighbors):
            choices = []
            for anchors in combinations(vertices(nb), 3):
                required = mask_of(anchors)
                if safe_pivot(anchors, v, self.dist):
                    prescribed = sum(e in self.dist for e in combinations(anchors, 2))
                    choices.append((-prescribed, anchors, required))
            self.pivots.append(sorted(choices))
        # Monotonicity in the placed vertices permits reusing equivalent prefixes.
        self.grow = lru_cache(None)(self._grow)

    def _grow(self, known):
        rows = []
        while known != self.full:
            for i, panel in enumerate(self.panels):
                if panel & ~known and (known & panel).bit_count() >= 3:
                    anchors = list(vertices(known & panel))[:3]
                    rows.append(dict(op="panel", face=i, anchors=anchors))
                    known |= panel
                    break
            else:
                contact = next(
                    (
                        (v, i, j, patch)
                        for v, i, j, patch, required in self.contacts
                        if patch & ~known and required & known == required
                    ),
                    None,
                )
                if contact:
                    v, i, j, patch = contact
                    rows.append(dict(op="contact", vertex=v, faces=[i, j], patch=patch))
                    known |= patch
                    continue
                available = []
                for v in vertices(self.full ^ known):
                    nb = self.neighbors[v] & known
                    if nb.bit_count() < 3:
                        continue
                    for neg_prescribed, anchors, required in self.pivots[v]:
                        if required & known == required:
                            available.append((-nb.bit_count(), neg_prescribed, v, anchors))
                            break
                if not available:
                    break
                _, _, v, centers = min(available)
                rows.append(dict(op="three_spheres", vertex=v, anchors=list(centers)))
                known |= 1 << v
        return known, rows

    def choices(self, known):
        for parent, child, e in self.hinges:
            child_mask = self.panels[child]
            if self.panels[parent] & ~known or not child_mask & ~known:
                continue
            # Three placed corners would already have triggered a panel step.
            if (known & child_mask).bit_count() == 2:
                yield dict(op="fold", edge=list(e), from_face=parent, to_face=child)

    def score(self, base, steps):
        """Rank schedules by the number of sign choices before unused distances arise."""
        known = self.panels[base]
        heights = 0
        first = []
        for s in steps:
            if s["op"] == "three_spheres":
                v = s["vertex"]
                heights += 1
                extra = (known & self.neighbors[v]).bit_count() - 3
                known |= 1 << v
            elif s["op"] == "contact":
                face = s["patch"]
                extra = sum(
                    ((self.neighbors[v] & known) & ~face).bit_count()
                    for v in vertices(face & ~known)
                )
                known |= face
            else:
                face = self.panels[s["face"] if s["op"] == "panel" else s["to_face"]]
                extra = sum(
                    ((self.neighbors[v] & known) & ~face).bit_count()
                    for v in vertices(face & ~known)
                )
                known |= face
            first.extend([heights] * min(extra, 2 - len(first)))
        first += [self.n + 1] * (2 - len(first))
        return first[1], first[0], heights, len(steps), base


def safe_pivot(centers, target, dist):
    """Return True only when the three centers are provably noncollinear.

    dist maps pairs of vertex labels to regular-polygon chord types (n, gap).
    Each entry must be a proved squared-distance constraint encoded as a chord type.
    The argument uses distinctness of vertices in a proper realization.
    """
    if len(centers) != 3 or len({*centers, target}) != 4:
        return False
    radii = tuple(_chord_kind(target, v, dist) for v in centers)
    if any(kind is None for kind in radii):
        return False
    pairs = tuple(_chord_kind(centers[i], centers[j], dist) for i, j in PAIRS)
    return _noncollinear(radii, pairs)


def mask_of(indices):
    return sum(1 << i for i in indices)


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


@lru_cache(None)
@ctx.workprec(160)
def chord(n, gap):
    if gap == 1:
        return arb(1)
    # Retain exact integral distances so more equality pivots can be certified.
    exact = {(4, 2): 2, (6, 2): 3, (6, 3): 4}
    if (n, gap) in exact:
        return arb(exact[n, gap])
    theta = arb.pi() / n
    return ((gap * theta).sin() / theta.sin()) ** 2


def _chord_kind(a, b, dist):
    value = dist.get((a, b))
    if value is None:
        value = dist.get((b, a))
    if value is None:
        return None
    n, gap = value
    gap = min(gap % n, -gap % n)
    if gap == 0:
        raise ValueError("A chord between distinct vertices must have positive length")
    return (3, 1) if gap == 1 else (n, gap)


@lru_cache(maxsize=8192)
def _noncollinear(target_kinds, center_kinds):
    radii2 = [chord(*kind) for kind in target_kinds]
    if len(set(target_kinds)) == 1 or radii2[0] == radii2[1] == radii2[2]:
        # Distinct points on one sphere cannot be collinear.
        return True

    squared = [None if kind is None else chord(*kind) for kind in center_kinds]
    if all(d is not None for d in squared):
        ab, ac, bc = squared
        gram4 = 4 * ab * ac - (ab + ac - bc) * (ab + ac - bc)
        if gram4 > 0:
            return True

    for middle in range(3):
        incident = [
            (a if b == middle else b, d)
            for (a, b), d in zip(PAIRS, squared)
            if d is not None and middle in (a, b)
        ]
        if len(incident) != 2:
            continue
        (a, da), (b, db) = incident
        # Distinct collinear points equidistant from the middle center must
        # be opposite ends of a diameter about it. Apply the midpoint identity.
        if da == db and not (radii2[a] + radii2[b] - 2 * (radii2[middle] + da)).contains(0):
            return True
    return False


# Signed-distance circuit.


class Circuit:
    def __init__(self):
        self.nodes = []
        self.ids = {}
        self.assertions = []
        self.zero = self.atom(0)
        self.one = self.atom(1)
        self.two = self.atom(2)

    def node(self, key):
        if key not in self.ids:
            self.ids[key] = len(self.nodes)
            self.nodes.append(key)
        return self.ids[key]

    def atom(self, k):
        return self.node(("int", k))

    def var(self, name):
        return self.node(("var", name))

    def calc(self, op, a, b):
        if op == "+":
            if a == self.zero:
                return b
            if b == self.zero:
                return a
        if op == "-":
            if a == b:
                return self.zero
            if b == self.zero:
                return a
        if op == "*":
            if self.zero in (a, b):
                return self.zero
            if a == self.one:
                return b
            if b == self.one:
                return a
        if op == "/":
            if b == self.zero:
                raise ArithmeticError("zero divisor in circuit")
            if a == self.zero:
                return self.zero
            if b == self.one:
                return a
        if op in ("+", "*") and a > b:
            a, b = b, a
        return self.node((op, a, b))

    def eq(self, a, b):
        if a != b:
            self.assertions.append(("=", a, b))

    def positive(self, a):
        self.assertions.append((">", a, self.zero))


class Construction:
    """Compile one marked hinge, face placements and all necessary closures."""

    def __init__(self, cycles, schedule, known):
        self.faces, self.stars = topology(cycles)
        self.labels = list(range(len(self.stars)))
        if set(self.stars) != set(self.labels):
            raise ValueError("Expected consecutive vertex indices")
        self.c = c = Circuit()
        self.x = (c.one, c.zero, c.zero)
        self.z = (c.zero, c.zero, c.one)
        self.angles = {}
        self.known = {}
        self.lift_inputs = []
        self.pos = {}
        self.normals = {}
        for n in sorted(set(map(len, self.faces))):
            t = c.one if n == 4 else c.var(f"corner_{n}")
            square = self.mul(t, t)
            den = self.add(c.one, square)
            self.angles[n] = (
                self.div(self.sub(c.one, square), den),
                self.div(self.mul(c.two, t), den),
            )

        self.coords_by_size = {}
        self.chord = lru_cache(None)(self.chord)
        self.lengths = {}
        self.face_chords = defaultdict(list)
        self.construction = set()
        self.fourth = {}
        self.schedule = schedule
        self.seed_edges = []
        for face in self.faces:
            for a, b in combinations(range(len(face)), 2):
                key = edge(face[a], face[b])
                gap = min(b - a, len(face) + a - b)
                self.face_chords[key].append((len(face), gap))
                self.lengths.setdefault(key, (len(face), gap))

        self.completed = known
        self.exact_constants = {}
        self.sqrt5_node = None
        for key in self.completed:
            self.lengths.setdefault(key, ("derived", 0))

    def add(self, a, b):
        return self.c.calc("+", a, b)

    def sub(self, a, b):
        return self.c.calc("-", a, b)

    def mul(self, a, b):
        return self.c.calc("*", a, b)

    def div(self, a, b):
        return self.c.calc("/", a, b)

    def scale(self, k, u):
        return tuple(self.mul(k, x) for x in u)

    def plus(self, u, v):
        return tuple(self.add(x, y) for x, y in zip(u, v))

    def minus(self, u, v):
        return tuple(self.sub(x, y) for x, y in zip(u, v))

    def dot(self, u, v):
        return self.add(self.add(self.mul(u[0], v[0]), self.mul(u[1], v[1])), self.mul(u[2], v[2]))

    def cross(self, u, v):
        return tuple(
            self.sub(
                self.mul(u[(i + 1) % 3], v[(i + 2) % 3]), self.mul(u[(i + 2) % 3], v[(i + 1) % 3])
            )
            for i in range(3)
        )

    def rotate(self, axis, perp, cs):
        return self.plus(self.scale(cs[0], perp), self.scale(cs[1], self.cross(axis, perp)))

    def norm_face(self, face_id):
        f = self.faces[face_id]
        a, b, c = (self.pos[v] for v in f[:3])
        # The oriented unit normal is the cross product of consecutive unit edges divided by sin(sector).
        s = self.angles[len(f)][1]
        return self.scale(self.div(self.c.one, s), self.cross(self.minus(b, a), self.minus(c, b)))

    def place_face(self, fi, a, b, n):
        f = self.faces[fi]
        i = f.index(a)
        if f[(i + 1) % len(f)] != b:
            raise ArithmeticError("oriented edge mismatch")
        self.normals[fi] = n
        d = self.minus(self.pos[b], self.pos[a])
        current = self.pos[b]
        alpha = self.angles[len(f)]
        for j in range(2, len(f)):
            d = self.rotate(n, d, (self.sub(self.c.zero, alpha[0]), alpha[1]))
            current = self.plus(current, d)
            self.pos.setdefault(f[(i + j) % len(f)], current)

    def cross_face(self, fi, fj, a, b):
        # fi traverses a->b. fj traverses b->a.
        directed = self.faces[fi]
        if directed[(directed.index(a) + 1) % len(directed)] != b:
            a, b = b, a
        axis = self.minus(self.pos[b], self.pos[a])
        co, sn = self.known[edge(a, b)]
        n = self.rotate(axis, self.normals[fi], (co, self.sub(self.c.zero, sn)))
        self.place_face(fj, b, a, n)

    def intrinsic(self, n):
        if n not in self.coords_by_size:
            zero, one = self.c.zero, self.c.one
            x = y = dy = zero
            dx = one
            ca, sa = self.angles[n]
            out = []
            for _ in range(n):
                out.append((x, y))
                x, y = self.add(x, dx), self.add(y, dy)
                dx, dy = (
                    self.sub(self.sub(zero, self.mul(ca, dx)), self.mul(sa, dy)),
                    self.sub(self.mul(sa, dx), self.mul(ca, dy)),
                )
            self.coords_by_size[n] = out
        return self.coords_by_size[n]

    def chord(self, n, gap):
        if gap == 1:
            return self.c.one
        if gap == 2:
            return self.mul(self.c.two, self.sub(self.c.one, self.angles[n][0]))
        x, y = self.intrinsic(n)[gap]
        return self.add(self.mul(x, x), self.mul(y, y))

    def rational(self, q):
        q = Q(q)
        a = self.c.atom(q.numerator)
        return a if q.denominator == 1 else self.div(a, self.c.atom(q.denominator))

    def exact_constant(self, value):
        if value in self.exact_constants:
            return self.exact_constants[value]
        a, b = value
        gate = self.rational(a)
        if b:
            if self.sqrt5_node is None:
                cot = self.c.node(("var", "corner_5"))
                self.sqrt5_node = self.mul(
                    self.rational(Q(5, 2)), self.sub(self.mul(cot, cot), self.c.one)
                )
            gate = self.add(gate, self.mul(self.rational(b), self.sqrt5_node))
        self.exact_constants[value] = gate
        return gate

    def length(self, a, b):
        k = edge(a, b)
        if k in self.completed:
            return self.exact_constant(self.completed[k])
        return self.chord(*self.lengths[k])

    def affine_panel(self, fi, ids):
        f = self.faces[fi]
        local = self.intrinsic(len(f))
        a, b, c = (local[f.index(v)] for v in ids)

        def cross(x, y):
            return self.sub(self.mul(x[0], y[1]), self.mul(x[1], y[0]))

        def sub(x, y):
            return tuple(self.sub(a, b) for a, b in zip(x, y))

        ab, ac = sub(b, a), sub(c, a)
        det = cross(ab, ac)
        # The three distinct vertices of a regular polygon are noncollinear.
        P, Q, R = (self.pos[v] for v in ids)
        e, g = self.minus(Q, P), self.minus(R, P)
        for j, v in enumerate(f):
            if v in self.pos:
                continue
            d = sub(local[j], a)
            self.pos[v] = self.plus(
                P,
                self.plus(
                    self.scale(self.div(cross(d, ac), det), e),
                    self.scale(self.div(cross(ab, d), det), g),
                ),
            )
        self.normals[fi] = self.norm_face(fi)

    def place_seed(self, row):
        fi, fj = row["from_face"], row["to_face"]
        a, b = row["edge"]
        key = edge(a, b)
        for idx in (fi, fj):
            f = self.faces[idx]
            if not any(edge(v, f[(j + 1) % len(f)]) == key for j, v in enumerate(f)):
                raise ValueError("Fold must join actual adjacent faces")
        if not set(self.faces[fi]) <= self.pos.keys():
            raise ValueError("The source face of a fold is not fully placed")
        i = len(self.seed_edges)
        co = self.c.node(("seedcos", i))
        si = self.c.node(("seedsin", i))
        self.c.eq(self.add(self.mul(co, co), self.mul(si, si)), self.c.one)
        self.known[key] = co, si
        self.seed_edges.append(row["edge"])
        self.normals[fi] = self.norm_face(fi)
        self.cross_face(fi, fj, a, b)

    def mark_new_chords(self, fi, before, anchors):
        # A panel deployment fixes distances among new vertices and its defining
        # anchors. A pre-existing vertex outside that anchor set supplies a genuine
        # joining condition and its row must remain visible as such.
        fresh = set(self.faces[fi]) - before
        self.construction.update(edge(a, b) for a in fresh for b in fresh | set(anchors) if a != b)

    def sphere(self, v, ids):
        if len(set(ids)) != 3 or any(i not in self.pos for i in ids) or v in self.pos:
            raise ValueError(
                "A signed sphere lift needs three distinct placed anchors and a new vertex"
            )
        a, b, c = (self.pos[j] for j in ids)
        e = self.minus(b, a)
        f = self.minus(c, a)
        normal = self.cross(e, f)

        def pivot(i, j):
            if edge(ids[i], ids[j]) in self.lengths:
                return self.length(ids[i], ids[j])
            x = self.minus(self.pos[ids[i]], self.pos[ids[j]])
            return self.dot(x, x)

        aa, bb, cc = pivot(0, 1), pivot(0, 2), pivot(1, 2)
        ab = self.div(self.sub(self.add(aa, bb), cc), self.c.two)
        ra, rb, rc = [self.length(v, w) for w in ids]
        m = self.div(self.add(self.sub(ra, rb), aa), self.c.two)
        n = self.div(self.add(self.sub(ra, rc), bb), self.c.two)
        g = self.sub(self.mul(aa, bb), self.mul(ab, ab))
        self.c.positive(g)
        r = self.sub(self.mul(bb, m), self.mul(ab, n))
        s = self.sub(self.mul(aa, n), self.mul(ab, m))
        tangent = self.plus(self.scale(r, e), self.scale(s, f))
        rad = self.sub(self.sub(self.mul(ra, g), self.mul(m, r)), self.mul(n, s))
        h = self.c.var(f"height{v}")
        self.c.eq(self.mul(h, h), rad)
        for w in self.pos:
            key = edge(v, w)
            if w in ids or key not in self.lengths:
                continue
            delta = self.minus(self.pos[w], a)
            constant = self.sub(
                self.mul(self.c.two, self.dot(tangent, delta)),
                self.mul(g, self.sub(self.add(ra, self.dot(delta, delta)), self.length(v, w))),
            )
            coefficient = self.mul(self.c.two, self.dot(normal, delta))
            signed = self.add(constant, self.mul(coefficient, h))
            norm = self.sub(
                self.mul(constant, constant), self.mul(self.mul(coefficient, coefficient), rad)
            )
            self.fourth[key] = dict(
                constant=constant,
                coefficient=coefficient,
                signed=signed,
                norm=norm,
                node=h,
                radicand=rad,
                centers=list(ids),
                vertex=v,
                extra_center=w,
            )
        self.pos[v] = self.plus(
            a, self.scale(self.div(self.c.one, g), self.plus(tangent, self.scale(h, normal)))
        )
        self.lift_inputs.append(
            dict(
                name=f"height{v}",
                vertex=v,
                node=h,
                radicand=rad,
                centers=list(ids),
            )
        )
        self.construction.update(edge(v, w) for w in ids)

    def run(self):
        plan = self.schedule
        base = plan["face"]
        a, b = self.faces[base][:2]
        self.pos[a], self.pos[b] = (self.c.zero,) * 3, self.x
        self.place_face(base, a, b, self.z)
        self.construction.update(edge(v, w) for v, w in combinations(self.faces[base], 2))
        for row in plan["steps"]:
            before = set(self.pos)
            op = row["op"]
            if op == "fold":
                self.place_seed(row)
                generated_face = row["to_face"]
                anchors = row["edge"]
            elif op == "panel":
                generated_face = row["face"]
                refs = row["anchors"]
                if len(set(refs)) != 3 or not set(refs) <= before.intersection(
                    self.faces[generated_face]
                ):
                    raise ValueError("A panel needs three distinct placed vertices of that face")
                self.affine_panel(generated_face, refs)
                anchors = refs
            elif op == "three_spheres":
                self.sphere(row["vertex"], row["anchors"])
                generated_face = None
            elif op == "contact":
                self.contact_step(row["vertex"], row["faces"])
                generated_face = None
            else:
                raise ValueError(f"Unknown construction step {op}")
            if generated_face is not None:
                self.mark_new_chords(generated_face, before, anchors)
        if self.seed_edges != plan["seed_folds"] or set(self.pos) != set(range(len(self.labels))):
            raise ValueError("Schedule does not cover the whole body with its declared folds")

    def closures(self):
        rows = []
        for key, uses in self.face_chords.items():
            v, w = key
            delta = self.minus(self.pos[v], self.pos[w])
            lhs = self.dot(delta, delta)
            for j, (n, gap) in enumerate(uses):
                rhs = self.chord(n, gap)
                row = dict(lhs=lhs, rhs=rhs)
                if j:
                    kind = "duplicate_face"
                elif key in self.fourth:
                    kind = "fourth_neighbor"
                    row.update(self.fourth[key])
                elif key in self.construction:
                    kind = "construction"
                else:
                    kind = "joining_distance"
                row["kind"] = kind
                rows.append(row)
                self.c.eq(lhs, rhs)
        return rows

    def contact_step(self, v, given):
        a, b, c, d = proper_contact_hypotheses(self.faces, self.stars, v, given, set(self.pos))
        star = self.stars[v]
        origin = self.pos[v]
        A, B, C = (self.minus(self.pos[w], origin) for w in (a, b, c))
        axis = self.plus(A, C)
        g = self.dot(axis, axis)
        self.c.positive(g)
        q = self.div(self.mul(self.c.two, self.dot(axis, B)), g)
        target = self.plus(origin, self.minus(self.scale(q, axis), B))
        if d in self.pos:
            for actual, required in zip(self.pos[d], target):
                self.c.eq(actual, required)
        else:
            self.pos[d] = target
            self.construction.update(edge(d, w) for w in (v, a, c))
        for prev, next_, j in star:
            before = set(self.pos)
            if set(self.faces[j]) - before:
                self.affine_panel(j, [v, prev, next_])
                self.mark_new_chords(j, before, [v, prev, next_])
