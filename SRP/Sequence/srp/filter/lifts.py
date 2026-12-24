"""Simplify proper sphere lifts and append necessary Gram equations.

Let a,b,c be three certified noncollinear centers for a new vertex v.
If a previously placed vertex w has the same prescribed distances to the
centers, properness forces v to be the reflection of w in their plane.

    h_v = -((b-a) cross (c-a)) dot (w-a).

The original squared-radius equation remains necessary, and h_v**2 > 0
excludes the coplanar coincidence. For equal legs from a and equal
corresponding radii, we can cancel the vanishing Gram factor as b approaches c.

    v = 2*a - w + 2*m*(e+f)/(A + e.f),
    e=b-a, f=c-a, A=e.e=f.f, m=(|w-a|^2-|w-b|^2+A)/2.

This substitution uses exact distances in Q(sqrt(5)). The four-sphere Gram
conditions and the normalization on the closed negative-cosine chart apply
to the general face alphabet.
"""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations

from .certificates import fingerprint


def proper_contact_hypotheses(faces, stars, vertex, given, placed):
    """Check the combinatorial hypotheses of the general proper half-turn.

    Distinct labels represent distinct points in the proper realizations
    being tested. Opposite panels must meet only at their common vertex,
    so the reflected branch's shared interior segment is forbidden.
    All recorded indices refer to the supplied normalized faces.
    """

    def require(condition, message):
        if not condition:
            raise ValueError("Unverified proper contact: " + message)

    star = stars.get(vertex, [])
    require(len(star) == 4, "the vertex must have four incident faces")
    rays = [row[0] for row in star]
    ids = [row[2] for row in star]
    require(len(set(rays + [vertex])) == 5, "four distinct neighbor labels are required")
    require(len(set(ids)) == 4, "four distinct faces are required")
    require(
        set(ids) == {i for i, face in enumerate(faces) if vertex in face},
        "the star must contain every incident face",
    )
    for i, (a, b, fi) in enumerate(star):
        require(b == rays[(i + 1) % 4], "the rays must follow the cyclic face order")
        face = faces[fi]
        j = face.index(vertex)
        require(
            {a, b} == {face[j - 1], face[(j + 1) % len(face)]},
            "the rays must be the actual edges at the contact",
        )
    sizes = [len(faces[i]) for i in ids]
    require(sizes[:2] == sizes[2:], "the sector angles must alternate")
    require(
        2 * (sizes[0] + sizes[1]) != sizes[0] * sizes[1], "the two sector angles must not sum to pi"
    )
    for i in range(2):
        intersection = set(faces[ids[i]]) & set(faces[ids[i + 2]])
        require(intersection == {vertex}, "opposite panels must share only the contact vertex")
    require(len(given) == 2 and len(set(given)) == 2, "two distinct placed faces are required")
    pair = next((i for i in range(4) if {ids[i], ids[(i + 1) % 4]} == set(given)), None)
    require(pair is not None, "the given faces must be adjacent in the star")
    require(all(set(faces[i]) <= placed for i in given), "both given faces must be fully placed")
    ordered_rays = [rays[(pair + i) % 4] for i in range(4)]
    return ordered_rays


# Prescribed chords and their exact planar completion in Q(sqrt(5)).


@lru_cache(maxsize=4)
def completed_face_metric(cycles):
    labels = sorted({v for face in cycles for v in face})
    return complete_distances(cycles, labels, known_chords(cycles))


def known_chords(faces):
    distances = {}
    for face in faces:
        if len(face) not in (3, 4, 5, 6, 10) or len(set(face)) != len(face):
            raise ValueError("Unsupported or repeated-vertex face")
        for i, j in combinations(range(len(face)), 2):
            key = edge(face[i], face[j])
            value = _chord(len(face), j - i)
            if key in distances and distances[key] != value:
                raise ValueError("Conflicting prescribed chords")
            distances[key] = value
    return distances


def complete_distances(faces, labels, distances):
    """Complete distances to a planar regular face from any three of them.

    Squared distances to points in a plane are affine in the unknown point's
    two in-plane coordinates and squared norm. Three noncollinear anchors
    therefore determine distances to every other vertex of that same face.
    The computation in Q(sqrt(5)) leaves the embedding unspecified.
    """
    known = dict(distances)
    proofs = []
    zero = (Q(0), Q(0))

    def distance(a, b):
        return zero if a == b else known.get(edge(a, b))

    changed = True
    while changed:
        changed = False
        for fi, face in enumerate(faces):
            # Three anchor rows are identities. Triangles have no fourth vertex.
            if len(face) == 3:
                continue
            for v in labels:
                if v in face:
                    continue
                anchors = [a for a in face if distance(v, a) is not None]
                if len(anchors) < 3:
                    continue
                a, b, c = anchors[:3]
                aa = distance(a, b)
                bb = distance(a, c)
                ab = _scale(_sub(_add(aa, bb), distance(b, c)), Q(1, 2))
                gram = _sub(_mul(aa, bb), _mul(ab, ab))
                if _sign(gram) <= 0:
                    raise ArithmeticError("Regular-face anchor triangle must be noncollinear")
                ra, rb, rc = [distance(v, w) for w in (a, b, c)]
                m = _scale(_add(_sub(ra, rb), aa), Q(1, 2))
                n = _scale(_add(_sub(ra, rc), bb), Q(1, 2))
                for x in face:
                    if x in (a, b, c):
                        continue
                    ax = distance(a, x)
                    xe = _scale(_sub(_add(ax, aa), distance(x, b)), Q(1, 2))
                    xf = _scale(_sub(_add(ax, bb), distance(x, c)), Q(1, 2))
                    lam = _div(_sub(_mul(bb, xe), _mul(ab, xf)), gram)
                    mu = _div(_sub(_mul(aa, xf), _mul(ab, xe)), gram)
                    value = _sub(_add(ra, ax), _scale(_add(_mul(lam, m), _mul(mu, n)), 2))
                    row = dict(
                        face=fi,
                        vertex=v,
                        target=x,
                        anchors=[a, b, c],
                        source_squared_distances=[_record(q) for q in (ra, rb, rc)],
                        affine_coefficients=[_record(lam), _record(mu)],
                        squared_distance=_record(value),
                    )
                    old = distance(v, x)
                    if old is not None:
                        if old != value:
                            row["existing_squared_distance"] = _record(old)
                            return (
                                known,
                                proofs,
                                dict(reason="inconsistent derived squared distance", witness=row),
                            )
                        continue
                    if _sign(value) <= 0:
                        return (
                            known,
                            proofs,
                            dict(
                                reason="nonpositive distance between distinct labels", witness=row
                            ),
                        )
                    known[edge(v, x)] = value
                    proofs.append(row)
                    changed = True
    return known, proofs, None


def edge(a, b):
    return tuple(sorted((a, b)))


def _chord(n, gap):
    """Exact squared unit-face chords as a+b*sqrt(5)."""
    gap = min(gap, n - gap)
    if gap == 1:
        return Q(1), Q(0)
    if n == 10 and gap > 1:
        return {2: (Q(5, 2), Q(1, 2)), 3: (Q(7, 2), Q(3, 2)), 4: (Q(5), Q(2)), 5: (Q(6), Q(2))}[gap]
    if n == 6 and gap in (2, 3):
        return Q(gap + 1), Q(0)
    if (n, gap) == (4, 2):
        return Q(2), Q(0)
    if (n, gap) == (5, 2):
        return Q(3, 2), Q(1, 2)
    raise ValueError("This exact chord implementation supports face sizes 3,4,5,6,10")


def _add(x, y):
    return x[0] + y[0], x[1] + y[1]


def _neg(x):
    return -x[0], -x[1]


def _sub(x, y):
    return _add(x, _neg(y))


def _scale(x, q):
    return x[0] * q, x[1] * q


def _mul(x, y):
    return x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def _div(x, y):
    den = y[0] * y[0] - 5 * y[1] * y[1]
    if not den:
        raise ZeroDivisionError("Zero element of Q(sqrt(5))")
    return _scale(_mul(x, (y[0], -y[1])), 1 / den)


def _sign(x):
    a, b = x
    if not b:
        return (a > 0) - (a < 0)
    if not a:
        return (b > 0) - (b < 0)
    if a > 0 and b > 0:
        return 1
    if a < 0 and b < 0:
        return -1
    comparison = a * a - 5 * b * b
    return ((comparison > 0) - (comparison < 0)) * (1 if a > 0 else -1)


def _record(x):
    return [str(q) for q in x]


# Gate substitutions for forced reflections.


def reflect(model, faces):
    """Replace forced signed heights while retaining the original face constraints.

    The input must be a fold circuit whose sphere centers already have a
    universal noncollinearity certificate. The normal planner checks this.
    A source coordinate is considered already determined only if every
    one of its original DAG nodes precedes the replaced height variable.
    """
    digest = fingerprint(faces)
    if digest != model["faces_sha256"]:
        raise ValueError("Face list and circuit differ")
    distances, proofs, contradiction = completed_face_metric(tuple(map(tuple, faces)))
    if contradiction is not None:
        result = dict(model, assertions=list(model["assertions"]))
        zero = next(i for i, n in enumerate(model["nodes"]) if tuple(n) == ("int", 0))
        result["assertions"].append([">", zero, zero])
        return result
    coords = dict(zip(model["labels"], model["positions"]))
    forced = {}
    stable = {}
    for h in model["heights"]:
        v = h["vertex"]
        centers = h["centers"]
        if len(set([v, *centers])) != 4:
            raise ValueError("Invalid sphere lift")
        profile = [distances.get(edge(v, c)) for c in centers]
        if any(d is None for d in profile):
            raise ValueError("Missing prescribed sphere radius")
        candidates = [
            w
            for w in model["labels"]
            if w not in [v, *centers]
            and max(coords[w]) < h["node"]
            and [distances.get(edge(w, c)) for c in centers] == profile
        ]
        if candidates:
            w = min(candidates)
            forced[h["node"]] = (h, w)
            # A symmetric projection avoids dividing by the entire Gram
            # determinant. Only substitute coordinate gates created after h:
            # earlier/shared constant coordinates retain their original form.
            if len(set(coords[v])) == 3 and min(coords[v]) > h["node"]:
                for a in centers:
                    b, c = [x for x in centers if x != a]
                    A = distances.get(edge(a, b))
                    R = distances.get(edge(w, a))
                    B = distances.get(edge(w, b))
                    if (
                        A is not None
                        and A == distances.get(edge(a, c))
                        and B == distances.get(edge(w, c))
                        and _sign(A) > 0
                        and _sign(R) > 0
                    ):
                        m = _scale(_add(_sub(R, B), A), Q(1, 2))
                        stable[h["node"]] = (a, b, c, A, m)
                        break
    if not forced and not proofs:
        return model
    dag = _DAG()
    mapping = {}
    extra = []
    coordinate_overrides = {}

    rational = dag.rational

    sqrt5 = None

    def constant(value):
        nonlocal sqrt5
        a, b = value
        if not b:
            return rational(a)
        if sqrt5 is None:
            # A decagonal chord can need sqrt(5) before a pentagon gate
            # appears in the original circuit. Intern the physical constant.
            cot = dag.node("var", "corner_5")
            # cot(pi/5)^2=1+2/sqrt(5), hence (5/2)*(cot^2-1)=sqrt(5).
            sqrt5 = dag.mul(rational(Q(5, 2)), dag.sub(dag.mul(cot, cot), dag.one))
        return dag.node("+", rational(a), dag.mul(rational(b), sqrt5))

    for i, (op, *args) in enumerate(model["nodes"]):
        if i in coordinate_overrides:
            mapping[i] = coordinate_overrides[i]
        elif i in forced:
            h, w = forced[i]
            a, b, c = [[mapping[j] for j in coords[v]] for v in h["centers"]]
            known = [mapping[j] for j in coords[w]]
            normal = dag.cross(dag.minus(b, a), dag.minus(c, a))
            height = dag.sub(dag.zero, dag.dot(normal, dag.minus(known, a)))
            mapping[i] = height
            extra.append([">", dag.mul(height, height), dag.zero])
            if i in stable:
                ca, cb, cc, A, m = stable[i]
                pa, pb, pc = [[mapping[j] for j in coords[x]] for x in (ca, cb, cc)]
                e, f = dag.minus(pb, pa), dag.minus(pc, pa)
                reflected = [dag.sub(dag.mul(rational(2), x), y) for x, y in zip(pa, known)]
                if _sign(m):
                    denominator = dag.node("+", constant(A), dag.dot(e, f))
                    extra.append([">", denominator, dag.zero])
                    factor = dag.node("/", constant(_scale(m, 2)), denominator)
                    reflected = [
                        dag.node("+", x, dag.mul(factor, dag.node("+", y, z)))
                        for x, y, z in zip(reflected, e, f)
                    ]
                for old, new in zip(coords[h["vertex"]], reflected):
                    if old in coordinate_overrides and coordinate_overrides[old] != new:
                        raise ValueError("Incompatible reflected coordinate substitutions")
                    coordinate_overrides[old] = new
        elif op in ("+", "-", "*", "/"):
            mapping[i] = dag.node(op, *(mapping[j] for j in args))
        else:
            mapping[i] = dag.node(op, *args)
    result = dag.remap(model, mapping)
    distinct = dict.fromkeys(map(tuple, result["assertions"]))
    result["assertions"] = [list(row) for row in distinct] + extra
    result["heights"] = [
        dict(h, node=mapping[h["node"]], radicand=mapping[h["radicand"]])
        for h in model["heights"]
        if h["node"] not in forced
    ]
    new_positions = dict(zip(result["labels"], result["positions"]))
    for proof in proofs:
        v, x = proof["vertex"], proof["target"]
        delta = dag.minus(new_positions[v], new_positions[x])
        lhs = dag.dot(delta, delta)
        rhs = constant(tuple(Q(q) for q in proof["squared_distance"]))
        result["assertions"].append(["=", lhs, rhs])
        result["closures"].append(dict(kind="joining_distance", lhs=lhs, rhs=rhs))
    return result


class _DAG:
    """Intern gate expressions, preserving any existing gate indices."""

    def __init__(self, nodes=None):
        self.nodes = [] if nodes is None else nodes
        self.memo = {}
        for i, (op, *args) in enumerate(self.nodes):
            if op in ("+", "*"):
                args.sort()
            self.memo.setdefault((op, *args), i)
        self.zero = self.node("int", 0)
        self.one = self.node("int", 1)

    def node(self, op, *args):
        if op in ("+", "*"):
            args = tuple(sorted(args))
        if op == "+":
            if args[0] == self.zero:
                return args[1]
            if args[1] == self.zero:
                return args[0]
        if op == "-":
            if args[0] == args[1]:
                return self.zero
            if args[1] == self.zero:
                return args[0]
        if op == "*":
            if self.zero in args:
                return self.zero
            if args[0] == self.one:
                return args[1]
            if args[1] == self.one:
                return args[0]
        if op == "/" and args[1] == self.one:
            return args[0]
        key = (op, *args)
        if key not in self.memo:
            self.memo[key] = len(self.nodes)
            self.nodes.append(list(key))
        return self.memo[key]

    def sub(self, a, b):
        return self.node("-", a, b)

    def mul(self, a, b):
        return self.node("*", a, b)

    def minus(self, a, b):
        return [self.sub(x, y) for x, y in zip(a, b)]

    def dot(self, a, b):
        value = self.zero
        for x, y in zip(a, b):
            value = self.node("+", value, self.mul(x, y))
        return value

    def cross(self, a, b):
        return [
            self.sub(self.mul(a[1], b[2]), self.mul(a[2], b[1])),
            self.sub(self.mul(a[2], b[0]), self.mul(a[0], b[2])),
            self.sub(self.mul(a[0], b[1]), self.mul(a[1], b[0])),
        ]

    def add(self, a, b):
        return self.node("+", a, b)

    def sum(self, terms):
        result = self.zero
        for term in terms:
            result = self.add(result, term)
        return result

    def rational(self, value):
        value = Q(value)
        numerator = self.node("int", value.numerator)
        return (
            numerator
            if value.denominator == 1
            else self.node("/", numerator, self.node("int", value.denominator))
        )

    def constant(self, value):
        a, b = value
        result = self.rational(a)
        if b:
            # Physical cot(pi/5)^2 = 1 + 2/sqrt(5).
            cot = self.node("var", "corner_5")
            sqrt5 = self.mul(self.rational(Q(5, 2)), self.sub(self.mul(cot, cot), self.one))
            result = self.add(result, self.mul(self.rational(b), sqrt5))
        return result

    def div(self, a, b):
        return self.node("/", a, b)

    def remap(self, model, mapping):
        """Reindex the positions, assertions and closure equations after a substitution."""
        fields = ("lhs", "rhs", "constant", "coefficient", "signed", "norm", "node", "radicand")
        rows = [dict(row) for row in model["closures"]]
        for row in rows:
            for key in fields:
                if key in row:
                    row[key] = mapping[row[key]]
        return dict(
            model,
            nodes=self.nodes,
            positions=[[mapping[j] for j in row] for row in model["positions"]],
            assertions=[[op, mapping[a], mapping[b]] for op, a, b in model["assertions"]],
            closures=rows,
        )


# Division-free four-sphere conditions.


def add_gram_conditions(model, faces):
    """Division-free four-sphere compatibility, before the target height.

    For placed centers a,b,c,d and a proposed point x, let e_i be the three
    center differences from a, H their Gram matrix, R=|x-a|^2, and
    m_i=(R+H_ii-|x-(a+e_i)|^2)/2.  The augmented Gram matrix

                           K = [[H,m],[m^T,R]]

    must be positive semidefinite and have determinant zero in R^3.  These
    conditions hold at singular center configurations too.  We add det(K)=0
    and the six nontrivial proper principal minors containing the last row.
    Center-only minors and the prescribed positive R are redundant.

    The fourth-neighbor eliminant equals -4*G*det(K), where G is the original
    three-center Gram determinant.  Computing det(K) directly removes that
    extraneous factor without dividing by G or assuming it is nonzero.

    Only prescribed or exactly completed distances are used.  A recorded
    sphere pivot is combined with each additional already-placed neighbor.
    All existing equations and signed heights remain in the copied model.
    """
    digest = fingerprint(faces)
    if model["faces_sha256"] != digest:
        raise ValueError("Face list and Gram circuit differ")
    # Appending gates never changes an existing node or assertion.
    result = dict(model, nodes=list(model["nodes"]), assertions=list(model["assertions"]))
    added = 0
    coords = dict(zip(model["labels"], model["positions"]))
    dag = _DAG(result["nodes"])
    if "face_chord_gates" in model:
        distances = {(a, b): gate for a, b, gate in model["face_chord_gates"]}

        def constant(gate):
            return gate

    else:
        distances, _, contradiction = completed_face_metric(tuple(map(tuple, faces)))
        if contradiction is not None:
            return result, 0
        constant = dag.constant
    rows = list(model["heights"])
    rows.extend(row for row in model["closures"] if row["kind"] == "fourth_neighbor")
    seen = set()
    old_assertions = {tuple(row) for row in result["assertions"]}

    def assertion(kind, gate):
        nonlocal added
        row = (kind, gate, dag.zero)
        if row not in old_assertions:
            result["assertions"].append(list(row))
            old_assertions.add(row)
            if kind == "=":
                added += 1

    def squared_distance(u, v):
        value = distances.get(edge(u, v))
        if value is not None:
            return constant(value)
        difference = dag.minus(coords[u], coords[v])
        return dag.dot(difference, difference)

    for row in rows:
        vertex, pivot, cutoff = row["vertex"], row["centers"], row["node"]
        if (
            len(pivot) != 3
            or len(set([vertex, *pivot])) != 4
            or any(v not in coords or max(coords[v]) >= cutoff for v in pivot)
            or any(edge(vertex, v) not in distances for v in pivot)
        ):
            continue
        extras = [
            w
            for w in model["labels"]
            if w not in [vertex, *pivot]
            and max(coords[w]) < cutoff
            and edge(vertex, w) in distances
        ]
        for extra in extras:
            centers = [*pivot, extra]
            key = (vertex, tuple(sorted(centers)))
            if key in seen:
                continue
            seen.add(key)
            anchor, *others = centers
            vectors = [dag.minus(coords[v], coords[anchor]) for v in others]
            H = [[None] * 3 for _ in range(3)]
            for i, v in enumerate(others):
                H[i][i] = squared_distance(anchor, v)
            for i, j in combinations(range(3), 2):
                known = distances.get(edge(others[i], others[j]))
                value = (
                    dag.mul(
                        dag.rational(Q(1, 2)), dag.sub(dag.add(H[i][i], H[j][j]), constant(known))
                    )
                    if known is not None
                    else dag.dot(vectors[i], vectors[j])
                )
                H[i][j] = H[j][i] = value
            radius = constant(distances[edge(vertex, anchor)])
            m = [
                dag.mul(
                    dag.rational(Q(1, 2)),
                    dag.sub(dag.add(radius, H[i][i]), constant(distances[edge(vertex, v)])),
                )
                for i, v in enumerate(others)
            ]
            determinant, minors = _gram_gates(dag, H, m, radius)
            assertion("=", determinant)
            for _, gate in minors:
                assertion(">=", gate)
    return result, added


def _gram_gates(dag, H, m, radius):
    """Return (4x4 determinant, target-containing 2x2/3x3 minors).

    Cofactor formulas use no variable denominator and are polynomial
    identities, including when the center Gram matrix has deficient rank.
    """
    two = dag.node("int", 2)

    def square(x):
        return dag.mul(x, x)

    minors = []
    for i in range(3):
        minors.append(((i, 3), dag.sub(dag.mul(H[i][i], radius), square(m[i]))))
    for i, j in combinations(range(3), 2):
        center_minor = dag.sub(dag.mul(H[i][i], H[j][j]), square(H[i][j]))
        mixed = dag.sum(
            [
                dag.mul(H[j][j], square(m[i])),
                dag.mul(H[i][i], square(m[j])),
                dag.sub(dag.zero, dag.mul(two, dag.mul(H[i][j], dag.mul(m[i], m[j])))),
            ]
        )
        minors.append(((i, j, 3), dag.sub(dag.mul(radius, center_minor), mixed)))
    a, b, c = H[0]
    d, e = H[1][1], H[1][2]
    f = H[2][2]
    cofactors = [
        [
            dag.sub(dag.mul(d, f), square(e)),
            dag.sub(dag.mul(c, e), dag.mul(b, f)),
            dag.sub(dag.mul(b, e), dag.mul(c, d)),
        ],
        [None, dag.sub(dag.mul(a, f), square(c)), dag.sub(dag.mul(b, c), dag.mul(a, e))],
        [None, None, dag.sub(dag.mul(a, d), square(b))],
    ]
    det_H = dag.sum(
        [dag.mul(a, cofactors[0][0]), dag.mul(b, cofactors[0][1]), dag.mul(c, cofactors[0][2])]
    )
    quadratic = dag.sum(
        [dag.mul(square(m[i]), cofactors[i][i]) for i in range(3)]
        + [
            dag.mul(two, dag.mul(dag.mul(m[i], m[j]), cofactors[i][j]))
            for i, j in combinations(range(3), 2)
        ]
    )
    return dag.sub(dag.mul(radius, det_H), quadratic), minors


# Isosceles sphere lifts on the closed negative-cosine chart.


def eligible(model, faces, plan):
    folds = [row for row in plan["steps"] if row["op"] == "fold"]
    if len(folds) != 1:
        return []
    fold = folds[0]
    parent, child = (faces[fold[k]] for k in ("from_face", "to_face"))
    if len(parent) != len(child):
        return []
    coords = dict(zip(model["labels"], model["positions"]))
    edges = {tuple(sorted((v, f[i - 1]))) for f in faces for i, v in enumerate(f)}
    accepted = []
    for height in model["heights"]:
        v = height["vertex"]
        if len(set(coords[v])) != 3 or min(coords[v]) <= height["node"]:
            continue
        centers = set(height["centers"])
        if not all(tuple(sorted((c, v))) in edges for c in centers):
            continue
        for anchor, hinge in (fold["edge"], fold["edge"][::-1]):
            left = adjacent_ray(parent, anchor, hinge)
            right = adjacent_ray(child, anchor, hinge)
            if centers != {anchor, left, right} or len(centers) != 3:
                continue
            if max(j for w in (anchor, hinge, left, right) for j in coords[w]) >= height["node"]:
                continue
            # Facing the oriented parent normal, its interior lies to the left
            # of its directed edge. At zero fold the child is on the opposite
            # side. Its normal rotates by minus the fold around the parent's
            # directed edge. Thus the child transverse ray in the (r,u x r)
            # basis has coefficients (-seedcos, sign*seedsin).
            sign = 1 if parent[(parent.index(anchor) + 1) % len(parent)] == hinge else -1
            accepted.append(
                (
                    height,
                    dict(
                        anchor=anchor, hinge=hinge, left=left, right=right, sine_sign=sign, vertex=v
                    ),
                )
            )
            break
    return accepted


def rewrite(model, accepted):
    """Rebuild once, applying all independently checked seed-only replacements."""
    coords = dict(zip(model["labels"], model["positions"]))
    by_node = {h["node"]: (h, proof) for h, proof in accepted}
    dag = _DAG()
    mapping = {}
    overrides = {}
    replacements = {}

    def scale(q, a):
        return [dag.mul(q, x) for x in a]

    def plus(a, b):
        return [dag.add(x, y) for x, y in zip(a, b)]

    cos_index = next(i for i, n in enumerate(model["nodes"]) if tuple(n) == ("seedcos", 0))
    sin_index = next(i for i, n in enumerate(model["nodes"]) if tuple(n) == ("seedsin", 0))
    for i, (op, *args) in enumerate(model["nodes"]):
        if i in overrides:
            mapping[i] = overrides[i]
        elif i in by_node:
            height, proof = by_node[i]
            anchor, hinge, left, right = (proof[k] for k in ["anchor", "hinge", "left", "right"])
            pos = {v: [mapping[j] for j in coords[v]] for v in [anchor, hinge, left, right]}
            u = dag.minus(pos[hinge], pos[anchor])
            e = dag.minus(pos[left], pos[anchor])
            f = dag.minus(pos[right], pos[anchor])
            a = dag.dot(e, u)
            r = dag.minus(e, scale(a, u))
            w = dag.cross(u, r)
            b2 = dag.dot(r, r)
            si = mapping[sin_index]
            if proof["sine_sign"] == -1:
                si = dag.sub(dag.zero, si)
            tau = dag.div(si, dag.sub(dag.one, mapping[cos_index]))
            normal = dag.minus(dag.minus(scale(b2, u), scale(a, r)), scale(dag.mul(a, tau), w))
            n2 = dag.dot(normal, normal)
            foot = scale(
                dag.div(dag.one, dag.mul(dag.node("int", 2), dag.add(dag.one, dag.dot(e, f)))),
                plus(e, f),
            )
            zrad = dag.div(dag.sub(dag.one, dag.dot(foot, foot)), n2)
            name = height["name"] + "_normalized"
            znode = dag.node("var", name)
            old = [[mapping[j] for j in coords[v]] for v in height["centers"]]
            oldnormal = dag.cross(dag.minus(old[1], old[0]), dag.minus(old[2], old[0]))
            mapping[i] = dag.mul(znode, dag.dot(normal, oldnormal))
            position = plus(pos[anchor], plus(foot, scale(znode, normal)))
            for oldnode, newnode in zip(coords[height["vertex"]], position):
                require(
                    oldnode not in overrides or overrides[oldnode] == newnode,
                    "Conflicting coordinate rewrites",
                )
                overrides[oldnode] = newnode
            replacements[i] = dict(node=znode, radicand=zrad, name=name)
        elif op in ("+", "-", "*", "/"):
            mapping[i] = dag.node(op, *(mapping[j] for j in args))
        else:
            mapping[i] = dag.node(op, *args)
    result = dag.remap(model, mapping)
    result["heights"] = [
        dict(row, **replacements[row["node"]])
        if row["node"] in replacements
        else dict(row, node=mapping[row["node"]], radicand=mapping[row["radicand"]])
        for row in model["heights"]
    ]
    return result


def adjacent_ray(face, anchor, hinge):
    i = face.index(anchor)
    a, b = face[i - 1], face[(i + 1) % len(face)]
    if hinge == a:
        return b
    if hinge == b:
        return a
    raise ValueError("The hinge must be an actual face edge")


def require(condition, message):
    if not condition:
        raise ValueError(message)
