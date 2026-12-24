"""Trilateration from a regular face or trihedral fan.

The three pairwise angles of a trihedral seed determine its rays up to
isometry. After this initial choice each sphere intersection retains both
signs. Exclusion requires a contradiction in every branch from one seed.
Distances, affine extensions and visibility margins are checked by integer
interval arithmetic even when their multipliers were found numerically.
"""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations

from .certificates import (
    ONE,
    ZERO,
    S,
    T,
    add,
    affine_rows,
    ceildiv,
    chord,
    cosine,
    cross,
    disjoint,
    divide,
    dot,
    fingerprint,
    key,
    mul,
    neg,
    norm,
    root,
    scale,
    square,
    sub,
    vadd,
    vmul,
    vsub,
)
from .proposals import (
    AffineProposals,
    DistanceProposals,
    ForcedDistances,
    kernel_weights,
)

MAX_NODES = 2048


def face_seed(faces):
    """Fix a largest face in the xy plane and try every extension."""
    index = max(range(len(faces)), key=lambda i: len(faces[i]))
    seed = faces[index]
    c = cosine(len(seed), 1)
    s = root(sub(ONE, square(c)))
    points = {
        seed[0]: (ZERO, ZERO, ZERO),
        seed[1]: (ONE, ZERO, ZERO),
        seed[2]: (add(ONE, c), s, ZERO),
    }
    coefficient = add(ONE, scale(c, 2))
    for i in range(3, len(seed)):
        delta = vsub(points[seed[i - 1]], points[seed[i - 2]])
        points[seed[i]] = vadd(points[seed[i - 3]], vmul(delta, coefficient))
    result = _search(faces, points, DistanceProposals(faces))
    if result["excluded"]:
        result["certificate"] = dict(
            format="interval-propagation-1",
            input_sha256=fingerprint(faces),
            max_nodes=result.get("nodes", 0) + 1,
            star=True,
            global_affine=True,
            seed_mode="large",
            forced=True,
            embedding=True,
            seed_index=index,
            anchor_limit=None,
            quotient_mirror=False,
            enhanced=True,
        )
    return dict(result, seed_face=index)


def fan_seeds(faces):
    """A verifiably impossible trihedral fan suffices to reject a map."""
    model = None
    for v, (_, corners) in sorted(fans(faces).items()):
        seed = _fan_seed(faces, v, corners)
        if seed["status"] == "impossible":
            return dict(excluded=True, reason=seed["reason"], seed_vertex=v)
        if seed["status"] == "ready":
            if model is None:
                model = DistanceProposals(faces)
            result = _search(faces, seed["positions"], model)
            if result["excluded"]:
                return dict(
                    result,
                    seed_vertex=v,
                    certificate=dict(
                        format="trihedral-standard-1",
                        input_sha256=fingerprint(faces),
                        seed_vertex=v,
                        seed_faces=seed["seed_faces"],
                        max_nodes=MAX_NODES,
                    ),
                )
    return dict(excluded=False, reason="no_trihedral_contradiction")


def _search(faces, points, model):
    n = max(map(max, faces)) + 1
    adjacency = [set() for _ in range(n)]
    chords = {}
    for f in faces:
        for i, j in combinations(range(len(f)), 2):
            pair = key(f[i], f[j])
            value = chord(len(f), j - i)
            if pair in chords:
                a, b = chords[pair]
                value = max(value[0], a), min(value[1], b)
                if value[0] > value[1]:
                    return dict(
                        excluded=True,
                        kind="conflicting chords",
                        resource_limited=False,
                        resource_reasons=[],
                    )
            chords[pair] = value
            adjacency[pair[0]].add(pair[1])
            adjacency[pair[1]].add(pair[0])
    distances = ForcedDistances(model, chords)
    for u, v in model.indices:
        adjacency[u].add(v)
        adjacency[v].add(u)

    collision_pairs = equal_sphere_pairs(faces)
    recurrences = []
    for face in faces:
        if len(face) < 4:
            continue
        a = add(ONE, scale(cosine(len(face), 1), 2))
        for direction in (face, list(reversed(face))):
            for k in range(len(face)):
                vertices = [direction[(k + j) % len(face)] for j in range(4)]
                recurrences.append((vertices, a))
    affine = AffinePropagation(faces)
    rejected = Counter()
    stack = [points]
    nodes = 0
    while stack:
        if nodes >= MAX_NODES:
            return dict(excluded=False, reason="node_limit")
        P = stack.pop()
        nodes += 1
        changed = True
        while changed:
            changed = False
            for v, a in recurrences:
                if v[3] not in P and all(u in P for u in v[:3]):
                    P[v[3]] = vadd(P[v[0]], vmul(vsub(P[v[2]], P[v[1]]), a))
                    changed = True
        if len(P) < n:
            affine.propagate(P)
        if any(
            u in P and v in P and disjoint(norm(vsub(P[u], P[v])), d)
            for (u, v), d in distances.items()
        ):
            rejected["distance contradiction"] += 1
        elif impossible_collision(P, collision_pairs):
            rejected["forced vertex collision"] += 1
        elif sphere_gram_contradiction(P, distances, adjacency, n):
            rejected["sphere Gram contradiction"] += 1
        elif intersects(faces, P):
            rejected["edge crosses face"] += 1
        elif impossible_kernel(faces, P):
            rejected["empty star kernel"] += 1
        elif len(P) == n:
            return dict(excluded=False, reason="surviving placement")
        else:
            anchors = _anchors(P, adjacency)
            if anchors is None:
                return dict(excluded=False, reason="uncertain anchors")
            children = _extend(P, distances, anchors)
            if children:
                stack.extend(children)
            else:
                rejected["negative height"] += 1
    return dict(
        excluded=True,
        kind="exhausted interval branches",
        nodes=nodes,
        leaves=sum(rejected.values()),
        reasons=dict(rejected),
        resource_limited=False,
        resource_reasons=[],
    )


def _anchors(P, adjacency):
    """Prefer many incident constraints, then a large certified area."""
    options = []
    for v, row in enumerate(adjacency):
        if v in P:
            continue
        anchors = sorted(row & P.keys())
        if len(anchors) >= 3:
            options.append((len(anchors), v, anchors))
    best = None
    for count, v, anchors in sorted(options, reverse=True):
        if best is not None and count < best[0][0]:
            break
        for a, b, c in combinations(anchors, 3):
            U = vsub(P[b], P[a])
            V = vsub(P[c], P[a])
            normal = cross(U, V)
            det = norm(normal)
            if det[0] <= S // 1000000:
                continue
            score = (count, det[0])
            if best is None or score > best[0]:
                best = (score, v, a, b, c, U, V, normal, det)
    return best


def _extend(P, D, anchors):
    """Intersect the three spheres. A negative upper height bound disproves both signs."""
    _, v, a, b, c, U, V, normal, det = anchors
    uu, vv, uv = norm(U), norm(V), dot(U, V)
    da, db, dc = D[key(v, a)], D[key(v, b)], D[key(v, c)]
    x = divide(sub(add(da, uu), db), (2 * S, 2 * S))
    y = divide(sub(add(da, vv), dc), (2 * S, 2 * S))
    alpha = divide(sub(mul(vv, x), mul(uv, y)), det)
    beta = divide(sub(mul(uu, y), mul(uv, x)), det)
    foot = vadd(vmul(U, alpha), vmul(V, beta))
    height = sub(da, norm(foot))
    if height[1] < 0:
        return ()
    offset = vmul(normal, root(divide((max(0, height[0]), height[1]), det)))
    origin = vadd(P[a], foot)
    return P | {v: vsub(origin, offset)}, P | {v: vadd(origin, offset)}


# Trihedral seeds.


def fans(faces):
    incident = {}
    for i, f in enumerate(faces):
        for j, v in enumerate(f):
            incident.setdefault(v, []).append((i, f[j - 1], f[(j + 1) % len(f)]))
    result = {}
    for v, corners in incident.items():
        if len(corners) != 3:
            continue
        rays = sorted({u for _, a, b in corners for u in (a, b)})
        pairs = {tuple(sorted((a, b))) for _, a, b in corners}
        if len(rays) == 3 and len(pairs) == 3 and all(a != b for _, a, b in corners):
            result[v] = (rays, corners)
    return result


@lru_cache(maxsize=4096)
def _cached_seed(faces, vertex):
    """Cholesky construction from the three labelled faces of a trihedral fan."""
    rays, corners = fans(faces)[vertex]
    dots = {tuple(sorted((a, b))): neg(cosine(len(faces[i]), 1)) for i, a, b in corners}
    a, b, c = rays
    ab, ac, bc = (dots[tuple(sorted(pair))] for pair in ((a, b), (a, c), (b, c)))
    by2 = sub(ONE, square(ab))
    if by2[1] < 0:
        return dict(status="impossible", reason="negative_second_Gram_pivot")
    by = root((max(0, by2[0]), by2[1]))
    if by[0] <= 0:
        return dict(status="unavailable", reason="uncertain_seed_denominator")
    cy = divide(sub(bc, mul(ab, ac)), by)
    cz2 = sub(sub(ONE, square(ac)), square(cy))
    if cz2[1] < 0:
        return dict(status="impossible", reason="negative_third_Gram_pivot")
    cz = root((max(0, cz2[0]), cz2[1]))
    points = {
        vertex: (ZERO, ZERO, ZERO),
        a: (ONE, ZERO, ZERO),
        b: (ab, by, ZERO),
        c: (ac, cy, cz),
    }
    for fi, _, _ in corners:
        f = faces[fi]
        j = f.index(vertex)
        walk = [f[(j - 1 + k) % len(f)] for k in range(len(f))]
        coefficient = add(ONE, scale(cosine(len(f), 1), 2))
        for k in range(3, len(walk)):
            u = walk[k]
            if u not in points:
                points[u] = vadd(
                    points[walk[k - 3]],
                    vmul(vsub(points[walk[k - 1]], points[walk[k - 2]]), coefficient),
                )
    return dict(
        status="ready",
        positions=points,
    )


def _fan_seed(faces, vertex, corners):
    seed_faces = tuple(tuple(faces[i]) for i, _, _ in corners)
    raw = _cached_seed(seed_faces, vertex)
    result = dict(raw)
    if "positions" in result:
        result["positions"] = dict(result["positions"])
        result["seed_faces"] = [i for i, _, _ in corners]
    return result


# Necessary conditions on a partial placement.


class AffinePropagation:
    """Certify and reuse affine formulas with a bound on the residual."""

    def __init__(self, faces):
        self.n = max(map(max, faces)) + 1
        self.rows = affine_rows(faces, anchored=False)
        self.cache = {}
        self.proposals = AffineProposals(self.n, self.rows)

    def propagate(self, P):
        labels = tuple(sorted(P))
        if labels not in self.cache:
            reps = []
            for v, coef in self.proposals.coefficients(labels):
                if (
                    type(v) is not int
                    or not 0 <= v < self.n
                    or v in P
                    or len(coef) != len(self.rows) + len(labels)
                    or any(type(c) is not int for c in coef)
                ):
                    raise ValueError("Invalid affine proposal")
                lo = [0] * self.n
                hi = [0] * self.n
                lo[v] = hi[v] = -S * T
                for c, row in zip(coef, self.rows):
                    for j, (a, b) in row.items():
                        lo[j] += min(c * a, c * b)
                        hi[j] += max(c * a, c * b)
                weights = coef[len(self.rows) :]
                for j, c in zip(labels, weights):
                    lo[j] += c * S
                    hi[j] += c * S
                # All coordinates have magnitude at most n: a seed vertex is
                # the origin and every graph edge has length one.
                error = self.n * sum(max(abs(a), abs(b)) for a, b in zip(lo, hi))
                reps.append((v, weights, error))
            self.cache[labels] = reps
        for v, weights, error in self.cache[labels]:
            result = []
            for axis in range(3):
                lo = hi = 0
                for j, c in zip(labels, weights):
                    a, b = P[j][axis]
                    lo += min(c * a, c * b)
                    hi += max(c * a, c * b)
                result.append(((lo - error) // T, ceildiv(hi + error, T)))
            P[v] = tuple(result)


def equal_sphere_pairs(faces):
    constraints = {}
    for f in faces:
        n = len(f)
        for i, j in combinations(range(n), 2):
            k = min(j - i, n - (j - i))
            token = ("unit",) if k == 1 else ("chord", n, k)
            constraints.setdefault(key(f[i], f[j]), set()).add(token)
    vertices = sorted({v for f in faces for v in f})
    result = []
    for v, w in combinations(vertices, 2):
        shared = []
        for a in vertices:
            if a in (v, w):
                continue
            va = constraints.get(key(v, a), set())
            wa = constraints.get(key(w, a), set())
            if va & wa:
                shared.append(a)
        if len(shared) >= 3:
            result.append((v, w, shared))
    return result


def impossible_collision(P, pairs):
    for v, w, shared in pairs:
        anchors = [a for a in shared if a in P]
        if len(anchors) < 3:
            continue
        for a, b, c in combinations(anchors, 3):
            normal = cross(vsub(P[b], P[a]), vsub(P[c], P[a]))
            if norm(normal)[0] <= 0:
                continue
            # Four noncoplanar sphere centers determine a point uniquely.
            for d in anchors:
                if d in (a, b, c):
                    continue
                volume = dot(normal, vsub(P[d], P[a]))
                if volume[0] > 0 or volume[1] < 0:
                    return True
            # Three noncollinear centers determine at most one point on each
            # strict side of their plane. Equal distances + equal sides force
            # v and w to coincide, forbidden for distinct polyhedron vertices.
            if v in P and w in P:
                sv = dot(normal, vsub(P[v], P[a]))
                sw = dot(normal, vsub(P[w], P[a]))
                if (sv[0] > 0 and sw[0] > 0) or (sv[1] < 0 and sw[1] < 0):
                    return True
    return False


def sphere_gram_contradiction(P, D, adj, n):
    # A sought point W with distances to known anchors must give a PSD Gram
    # matrix of (b-a,c-a,W-a). No rank test or division by a small minor needed.
    for v in range(n):
        if v in P:
            continue
        anchors = sorted(adj[v] & P.keys())
        if len(anchors) < 2:
            continue
        for a, b in combinations(anchors, 2):
            U = vsub(P[b], P[a])
            uu = norm(U)
            da, db = D[key(v, a)], D[key(v, b)]
            x = divide(sub(add(da, uu), db), (2 * S, 2 * S))
            if sub(mul(da, uu), square(x))[1] < 0:
                return True
        for a, b, c in combinations(anchors, 3):
            U = vsub(P[b], P[a])
            V = vsub(P[c], P[a])
            uu, vv, uv = norm(U), norm(V), dot(U, V)
            da, db, dc = D[key(v, a)], D[key(v, b)], D[key(v, c)]
            x = divide(sub(add(da, uu), db), (2 * S, 2 * S))
            y = divide(sub(add(da, vv), dc), (2 * S, 2 * S))
            det = sub(
                add(mul(mul(uu, vv), da), scale(mul(mul(uv, x), y), 2)),
                add(add(mul(uu, square(y)), mul(vv, square(x))), mul(da, square(uv))),
            )
            if det[1] < 0:
                return True
    return False


def intersects(faces, P):
    edges = set()
    for f in faces:
        for u, v in zip(f, f[1:] + f[:1]):
            if u in P and v in P:
                edges.add(key(u, v))
    for face in faces:
        if not all(v in P for v in face):
            continue
        for i in range(1, len(face) - 1):
            a, b, c = [P[v] for v in (face[0], face[i], face[i + 1])]
            normal = cross(vsub(b, a), vsub(c, a))
            for u, v in edges:
                if u in face or v in face:
                    continue
                p, q = P[u], P[v]
                sp = dot(normal, vsub(p, a))
                sq = dot(normal, vsub(q, a))
                if sp[1] < 0 and sq[0] > 0:
                    pass
                elif sq[1] < 0 and sp[0] > 0:
                    p, q = q, p
                    sp, sq = sq, sp
                else:
                    continue
                # sp < 0 < sq; t = -sp/(sq-sp) is rigorously inside (0,1).
                t = divide(neg(sp), sub(sq, sp))
                point = vadd(p, vmul(vsub(q, p), t))
                if all(
                    dot(normal, cross(vsub(y, x), vsub(point, x)))[0] > 0
                    for x, y in ((a, b), (b, c), (c, a))
                ):
                    return True
    return False


def impossible_kernel(faces, P):
    edges = defaultdict(list)
    for f in faces:
        for u, v in zip(f, f[1:] + f[:1]):
            edges[tuple(sorted((u, v)))].append(1 if u < v else -1)
    if any(len(signs) != 2 or sum(signs) != 0 for signs in edges.values()):
        return False
    normals = []
    rhs = []
    for f in faces:
        if not all(v in P for v in f[:3]):
            continue
        a, b, c = [P[v] for v in f[:3]]
        normal = cross(vsub(b, a), vsub(c, a))
        normals.append(normal)
        rhs.append(dot(normal, a))
    if len(normals) < 4:
        return False
    n = max(map(max, faces)) + 1
    for sign in (-1, 1):
        weights = kernel_weights(normals, rhs, n, sign)
        if weights is None:
            return False
        if len(weights) != len(normals) or any(type(w) is not int or w < 0 for w in weights):
            raise ValueError("Invalid visibility multipliers")
        # A point in the kernel satisfies the weighted inequality. Its
        # coordinates have magnitude <= n, so the left side is >= -error.
        total = [ZERO, ZERO, ZERO]
        right = ZERO
        for weight, normal, value in zip(weights, normals, rhs):
            right = add(right, scale(value, weight * sign))
            for j in range(3):
                total[j] = add(total[j], scale(normal[j], weight * sign))
        error = n * sum(max(abs(a), abs(b)) for a, b in total)
        if right[1] >= -error:
            return False
    return True
