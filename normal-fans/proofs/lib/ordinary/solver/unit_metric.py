"""Exclude unit-face maps by certifying another convex realization of the metric.

A map with a strict angular fan and equiangular faces has a unit realization.
Triangulate the unit faces, flip intrinsically convex quadrilaterals, then
prove that the resulting metric has a convex realization with MORE maximal
edges. Alexandrov uniqueness therefore rules out the original fan.

Floating point only proposes flips and a root. The proof replays each flip
intrinsically, checks an interval Newton inclusion and tests strict supports.
"""

from fractions import Fraction

import numpy as np
from scipy.linalg import qr
from scipy.optimize import least_squares
from flint import arb, arb_mat, ctx

if not __debug__:
    raise RuntimeError("Metric verification requires Python assertions")


def _cycles(perm):
    """Start each cycle at its least dart, in increasing order."""
    if sorted(perm) != list(range(len(perm))):
        raise ValueError("Invalid dart permutation")
    seen = set()
    for d in range(len(perm)):
        if d not in seen:
            cycle = []
            while d not in seen:
                seen.add(d)
                cycle.append(d)
                d = perm[d]
            yield tuple(cycle)


class CoreTopology:
    """A dart starts at its labelled corner and follows a face boundary."""

    def __init__(self, core):
        if not core or any(len(row) != 3 or any(type(x) is not int for x in row) for row in core):
            raise ValueError("Expected integer (label, next, opposite) triples")
        self.label, self.follow, self.twin = map(list, zip(*core))
        k, n, o = self.label, self.follow, self.twin
        self.faces = list(_cycles(n))
        self.prev = {j: i for i, j in enumerate(n)}
        darts = range(len(core))
        if any(o[d] not in darts or o[d] == d or o[o[d]] != d for d in darts):
            raise ValueError("Invalid opposite darts")
        if min(k) < 3:
            raise ValueError("A face angle label must be at least three")
        seen, queue = {0}, [0]
        for d in queue:
            for e in (n[d], o[d]):
                if e not in seen:
                    seen.add(e)
                    queue.append(e)
        if len(seen) != len(core):
            raise ValueError("Disconnected face map")
        self.stars = list(_cycles([n[t] for t in o]))
        if len(self.stars) - len(core) // 2 + len(self.faces) != 2:
            raise ValueError("Expected a spherical face map")
        self.vid = {d: s[0] for s in self.stars for d in s}
        for f in self.faces:
            if len({self.vid[d] for d in f}) != len(f):
                raise ValueError("Face has repeated vertex")
            labels = {k[d] for d in f}
            if labels != {len(f)} and not (
                labels <= {3, 6} and sum(Fraction(1, k[d]) for d in f) == 1
            ):
                raise ValueError("Invalid residual face")
        for s in self.stars:
            if len(s) < 3 or sum(Fraction(k[d] - 2, k[d]) for d in s) >= 2:
                raise ValueError("Expected a genuine positive-curvature vertex")


def dart_actions(t):
    """The image of one corner and the orientation determine every image."""
    n, o, p = t.follow, t.twin, t.prev
    # With corner names fixed, reversal crosses the preceding edge and
    # advances once on the opposite face to recover the correct corner.
    reflected = [n[o[p[d]]] for d in range(len(o))]
    for turn, across in ((n, o), (p, reflected)):
        for root in range(len(o)):
            image, queue = {0: root}, [0]
            for d in queue:
                j = image[d]
                if t.label[d] != t.label[j]:
                    break
                for a, b in ((n[d], turn[j]), (o[d], across[j])):
                    if a not in image:
                        image[a] = b
                        queue.append(a)
                    elif image[a] != b:
                        break
                else:
                    continue
                break
            else:
                assert len(set(image.values())) == len(o)
                yield image


def edge(a, b):
    return (a, b) if a < b else (b, a)


def source(t):
    ids = sorted(t.vid[s[0]] for s in t.stars)
    faces = [tuple(ids.index(t.vid[d]) for d in f) for f in t.faces]
    return faces, ids


def triangulate(faces, exact=False):
    # Values are squared intrinsic edge lengths.
    pentagon_diagonal = (3 + arb(5).sqrt()) / 2 if exact else (3 + 5**0.5) / 2
    tri = []
    lengths = {}
    for f in faces:
        assert len(f) in (3, 4, 5)
        for a, b in zip(f, f[1:] + f[:1]):
            lengths[edge(a, b)] = 1
        for j in range(1, len(f) - 1):
            tri.append((f[0], f[j], f[j + 1]))
            if j > 1:
                lengths[edge(f[0], f[j])] = 2 if len(f) == 4 else pentagon_diagonal
    if exact:
        lengths = {e: arb(v) for e, v in lengths.items()}
    return tri, lengths


def hinges(tri):
    side = {}
    for f in tri:
        for i in range(3):
            a, b, c = f[i:] + f[:i]
            assert (a, b) not in side
            side[a, b] = c
    return [(a, b, c, side[b, a]) for (a, b), c in side.items() if a < b]


def flip(tri, D, h):
    a, b, c, d = h
    assert edge(c, d) not in D and len(set(h)) == 4
    l = D[a, b] ** 0.5

    # The unfolded vertices have coordinates (0,0), (l,0), (x,y),
    # (u,-v). Their new diagonal must cross strictly inside the old one.
    def get(z):
        first, second = D[edge(a, z)], D[edge(b, z)]
        x = (l * l + first - second) / (2 * l)
        assert first > x * x
        return x, (first - x * x) ** 0.5

    x, y = get(c)
    u, v = get(d)
    assert 0 < x * v + u * y < l * (v + y)
    del D[a, b]
    D[edge(c, d)] = (x - u) * (x - u) + (y + v) * (y + v)
    tri[:] = [f for f in tri if a not in f or b not in f] + [(a, d, c), (c, d, b)]


# Numerical proposal only.
def fit(X, D):
    a, b = np.array(list(D)).T

    def err(x):
        h = x.reshape((-1, 3))[a] - x.reshape((-1, 3))[b]
        return np.sum(h * h, axis=1) - np.array(list(D.values()))

    def jac(x):
        h = x.reshape((-1, 3))[a] - x.reshape((-1, 3))[b]
        J = np.zeros((len(D), len(X), 3))
        J[np.arange(len(D)), a] = 2 * h
        J[np.arange(len(D)), b] = -2 * h
        return J.reshape((len(D), -1))

    sol = least_squares(err, X.ravel(), jac=jac, max_nfev=100, ftol=1e-13, xtol=1e-13, gtol=1e-13)
    return sol.x.reshape((-1, 3))


def propose(faces, n):
    tri, D = triangulate(faces)
    A = np.zeros((n, n))
    for f in faces:
        for a, b in zip(f, f[1:] + f[:1]):
            A[a, b] = 1
    _, Q = np.linalg.eigh(np.diag(A.sum(axis=0)) - A)
    X = Q[:, 1:4].copy()
    X /= np.linalg.norm(X, axis=1)[:, None]
    a, b, c = np.array(tri).T
    if np.sum(np.einsum("ij,ij->i", np.cross(X[a], X[b]), X[c])) < 0:
        X[:, -1] *= -1
    X /= np.mean(np.linalg.norm(X[a] - X[b], axis=1) / [D[edge(i, j)] ** 0.5 for i, j in zip(a, b)])
    history = []
    for k in range(25):
        X = fit(X, D)
        edges = hinges(tri)
        a, b, c, d = np.array(edges).T
        v = np.einsum("ij,ij->i", np.cross(X[b] - X[a], X[c] - X[a]), X[a] - X[d])
        H = sorted(zip(v, edges))
        if H[0][0] >= -1e-7:
            return history, X, {h[:2] for sign, h in H if abs(sign) < 1e-7}
        seen = set()
        for sign, h in H:
            if sign >= -1e-7:
                break
            if seen.intersection(h):
                continue
            try:
                flip(tri, D, h)
            except AssertionError:
                continue
            history.append(h)
            seen.update(h)
        if not seen:
            # Escape an inward degree-three tip.
            for i in range(n):
                adj = [u for u, v in D if v == i] + [v for u, v in D if u == i]
                if len(adj) != 3:
                    continue
                if any(i in h[:2] and z < -1e-7 for z, h in H):
                    a, b, c = X[adj]
                    m = np.cross(b - a, c - a)
                    X[i] -= 2 * m * np.dot(X[i] - a, m) / np.dot(m, m)
                    break
            else:
                break
    raise ValueError("no convex proposal")


def intrinsic(faces, history):
    tri, D = triangulate(faces, exact=True)
    lengths = {e: "1" if d == 1 else "2" if d == 2 else "p" for e, d in D.items()}
    # Structural labels prove exact equality within symmetry orbits.
    owner = {frozenset(f): j for j, V in enumerate(faces) for f in tri if set(f) <= set(V)}
    undo = {}
    for step, h in enumerate(history):
        a, b, c, d = h
        assert h in hinges(tri)
        tags = [owner.pop(frozenset((a, b, u))) for u in (c, d)]
        e = edge(c, d)
        old = lengths.pop((a, b))
        flip(tri, D, h)
        if tags[0] == tags[1] and tags[0] >= 0:
            # Diagonal of a square or pentagon inside the same face.
            label = old
            tag = tags[0]
        elif tags[0] == tags[1] and undo[tags[0]][0] == e:
            label = undo[tags[0]][1]
            tag = -step - 1
        else:
            side = sorted(lengths[edge(i, j)] for i in (a, b) for j in (c, d))
            # The shape of two triangles on opposite banks is fixed by
            # their lengths. A pentagon diagonal with the four displayed
            # sides is the four-corner subquadrangle of a regular pentagon.
            label = min(
                repr((old, *(lengths[edge(i, j)] for i in p for j in q)))
                for p in ((a, b), (b, a))
                for q in ((c, d), (d, c))
            )
            tag = -step - 1
            if old == "p" and side == ["1", "1", "1", "p"]:
                label = "p"
            if old == "2" and side == ["1"] * 4:
                label = "2"
        if tag < 0:
            undo[tag] = ((a, b), old)
        for z in (a, b):
            owner[frozenset((c, d, z))] = tag
        lengths[e] = label
    return tri, D, lengths, owner


def frame(t, ids, faces, flat, D, lengths, X):
    # One rigid symmetry suffices for unchanged flat faces here. A mirror
    # interchanging both pairs of ends on opposite unit sides makes those
    # sides parallel in one plane. Strict orientation below rules out a bow tie.
    # An order-k rotation forces a k-orbit to be regular in its plane.
    n = len(ids)
    if not flat:
        return X, np.eye(3 * n, dtype=int), list(D)
    for act in dart_actions(t):
        g = [ids.index(t.vid[act[d]]) for d in ids]
        assert sorted(g) == list(range(n))
        if not all(lengths.get(edge(g[u], g[v])) == lengths[u, v] for u, v in D):
            continue
        m = len(faces[flat[0]])
        assert m in (4, 5)
        mirror = m == 4 and all(g[g[i]] == i for i in range(n))
        if mirror:

            def ok(f):
                return len(f) == 4 and any(
                    g[f[j]] == f[(j + 1) % 4] and g[f[(j + 2) % 4]] == f[(j + 3) % 4]
                    for j in range(4)
                )
        else:

            def ok(f):
                return len(f) == m and any(
                    all(g[f[j]] == f[(j + b) % m] for j in range(m)) for b in (-1, 1)
                )

        if not all(ok(faces[j]) for j in flat):
            continue
        if mirror:
            k = 2
            M = np.diag([-1, 1, 1]).astype(object)
            axis = (X[g] - X)[np.argmax(np.linalg.norm(X[g] - X, axis=1))]
        else:
            k = m
            c = (arb(5).sqrt() - 1) / 4 if m == 5 else arb(0)
            s = (1 - c * c).sqrt()
            M = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], dtype=object)
            axis = np.cross(X, X[g]).sum(axis=0)
        axis = axis / np.linalg.norm(axis)
        v = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
        v /= np.linalg.norm(v)
        frame = np.array([axis, v, np.cross(axis, v)])
        if not mirror:
            frame = np.roll(frame, -1, axis=0)
        Y = (X - X.mean(axis=0)) @ frame.T
        G = np.zeros((3 * n, 3 * n), dtype=object)
        seen = set()
        r = 0
        for i in range(n):
            if i in seen:
                continue
            if g[i] == i:
                if not mirror:
                    break
                G[3 * i + 1 : 3 * i + 3, r : r + 2] = np.eye(2, dtype=int)
                r += 2
                continue
            mat = np.eye(3, dtype=object)
            v = i
            for _ in range(k):
                if v in seen:
                    break
                seen.add(v)
                G[3 * v : 3 * v + 3, r : r + 3] = mat
                mat = M @ mat
                v = g[v]
            if v != i or len({a[i] for a in powers(g, k)}) != k:
                break
            r += 3
        else:
            E = [(u, v) for u, v in D if (u, v) == min(edge(a[u], a[v]) for a in powers(g, k))]
            assert {edge(a[u], a[v]) for u, v in E for a in powers(g, k)} == set(D)
            if len(E) != r - (3 if mirror else 2):
                continue
            return Y, G[:, :r], E
    raise ValueError("no symmetry")


def powers(g, k):
    f = list(range(len(g)))
    for _ in range(k):
        yield f
        f = [g[i] for i in f]


def interval(Y, G, E, D):
    # Independent position variables y give all vertices by the linear map
    # G. QR chooses some coordinates to hold fixed and an equally sized
    # system of free coordinates and squared-distance equations.
    A = np.array(G, dtype=float)
    y = np.linalg.lstsq(A, Y.ravel(), rcond=None)[0]
    H = G.reshape((len(Y), 3, -1))
    B = np.array([H[a] - H[b] for a, b in E])
    C = np.array(B, dtype=float)
    J = 2 * np.einsum("ij,ijk->ik", C @ y, C)
    p = qr(J, pivoting=True)[-1][: len(E)]
    N = len(E)
    y = np.array([arb(float(u)) for u in y], dtype=object)
    x = B @ y
    rhs = arb_mat(N, 1, [sum(t * t for t in x[i]) - D[e] for i, e in enumerate(E)])
    box = y.copy()
    rho = 2**-26
    for i in p:
        box[i] += arb(0, rho)
    J = 2 * (((B @ box)[:, None, :]) @ B[:, :, p])[:, 0, :]
    # A Jacobian enclosure J on this box contains the averaged Jacobian
    # from its centre to any point. If J is invertible and each Newton
    # correction is smaller than rho, Brouwer applied to
    # x -> centre - averaged_J(x)^(-1) F(centre) gives an exact zero.
    assert len(set(p)) == N
    inv = arb_mat(N, N, J.ravel().tolist()).inv()
    shift = inv * rhs
    assert all(abs(s) < rho for s in shift.entries())
    return (G @ box).reshape((-1, 3))


def seed(code):
    """Return a JSON-serializable hint. No property of this hint is trusted."""
    faces, ids = source(CoreTopology(code))
    history, X, removed = propose(faces, len(ids))
    # Fix the Euclidean frame before saving a numerical hint. Three
    # distinct extreme vertices are noncollinear. Round only the hint,
    # never the intrinsic metric or any of the bounds used to verify it.
    Z = X - X[0]
    a = Z[1] / np.linalg.norm(Z[1])
    c = np.cross(a, Z[2])
    c /= np.linalg.norm(c)
    Y = Z @ np.array([a, np.cross(c, a), c]).T
    xyz = [[round(float(x) * 10**11) / 10**11 for x in row] for row in Y]

    # Flips on disjoint vertex sets commute. Preserve the order of every
    # intersecting pair, sorting only within independent levels.
    level = [0] * len(ids)
    moves = []
    for h in history:
        k = 1 + max(level[i] for i in h)
        for i in h:
            level[i] = k
        moves.append((k, h))
    return dict(flips=[h for k, h in sorted(moves)], xyz=xyz, flat=sorted(removed))


def verify(code, hint):
    """Replay a metric witness. Every successful proof excludes one strict fan.

    Numerical seeds choose coordinates and an order of intrinsic flips only.
    Arb intervals and exact symmetry constraints verify the resulting hull.
    """
    if not __debug__:
        raise RuntimeError("Do not disable certificate assertions")
    assert all(k in (3, 4, 5) for k, _, _ in code)
    t = CoreTopology(code)
    faces, ids = source(t)
    assert all(len(f) == t.label[f[0]] and len({t.label[d] for d in f}) == 1 for f in t.faces)
    for name in ("flips", "flat"):
        assert all(all(type(i) is int and 0 <= i < len(ids) for i in row) for row in hint[name])
    history = list(map(tuple, hint["flips"]))
    X = np.asarray(hint["xyz"], dtype=float)
    removed = set(map(tuple, hint["flat"]))
    assert len(removed) == len(hint["flat"])
    assert X.shape == (len(ids), 3) and np.isfinite(X).all()
    with ctx.workprec(128):
        tri, D, lengths, owners = intrinsic(faces, history)
        assert removed <= set(D) and len(D) == 3 * len(ids) - 6
        flat = sorted({owners[frozenset(f)] for f in tri if any(set(e) <= set(f) for e in removed)})
        assert all(j >= 0 for j in flat)
        for j in flat:
            f = faces[j]
            boundary = {edge(a, b) for a, b in zip(f, f[1:] + f[:1])}
            assert all(lengths[e] == "1" for e in boundary)
            inner = {e for e in D if set(e) <= set(f)} - boundary
            assert sum(v == j for v in owners.values()) == len(f) - 2
            assert len(inner) == len(f) - 3 and inner <= removed
            assert not boundary.intersection(removed)
        assert len(D) - len(removed) > len(code) // 2
        for e in removed:
            del D[e]
            del lengths[e]
        Y, G, E = frame(t, ids, faces, flat, D, lengths, X)
        P = interval(Y, G, E, D)
        for a, b, c in tri:
            j = owners[frozenset((a, b, c))]
            support = set(faces[j]) if j in flat else {a, b, c}
            normal = np.cross(P[b] - P[a], P[c] - P[a])
            assert all(normal @ (P[a] - P[v]) > 0 for v in range(len(P)) if v not in support)
        for j in flat:
            f = faces[j]
            normal = np.cross(P[f[1]] - P[f[0]], P[f[2]] - P[f[0]])
            for i in range(len(f)):
                a, b = f[i - 1], f[i]
                for z in set(f) - {a, b}:
                    assert normal @ np.cross(P[b] - P[a], P[z] - P[a]) > 0
        return len(history), len(removed), len(D) - len(code) // 2
