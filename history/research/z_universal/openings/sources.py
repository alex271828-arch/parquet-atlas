"""Exact unit sources and candidate augmented parents for the equality theorem.

Site numbers are zero-based among the twelve pentagons of the source model.
Only their angle-labelled maps are needed. No stored PP is read.
"""

from collections import Counter
from functools import lru_cache, total_ordering
from itertools import combinations
from math import sqrt

from flint import fmpq as Q

from orbits import symmetries


def cap(start, rim, rotunda):
    """A pentagonal rotunda or a half dodecahedron, with oriented decagon rim."""
    top = [start + i for i in range(5)]
    middle = [v + 5 for v in top]
    faces = [top]
    for i, x in enumerate(top):
        y = top[(i + 1) % 5]
        if rotunda:
            faces += [
                [y, x, middle[i]],
                [x, middle[i - 1], rim[2 * i - 1], rim[2 * i], middle[i]],
                [middle[i], rim[2 * i], rim[2 * i + 1]],
            ]
        else:
            faces.append([y, x, rim[2 * i], rim[2 * i + 1], rim[(2 * i + 2) % 10]])
    return faces


def model(rotunda, shift, elongated=False):
    """Join opposite caps directly, or interpose the twenty-triangle antiprism."""
    north = list(range(20, 30))
    south = list(range(30, 40)) if elongated else north
    faces = cap(0, north, rotunda)
    faces += cap(10, [south[(shift - i) % 10] for i in range(10)], rotunda)
    if elongated:
        for i in range(10):
            j = (i + 1) % 10
            faces += [[north[j], north[i], south[i]], [south[i], south[j], north[j]]]
    return [(f, [len(f)] * len(f)) for f in faces]


# Ordered field tower R -> R[sqrt(5)] -> ...[q] -> ...[H], starting at R = Q.
# A value a + b*sqrt(r) has level n, where r belongs to level n-1.
# Collapse exact zeros immediately. The ordering compares by squaring only
# when the two terms have opposite signs.
def _level(x):
    return x.n if isinstance(x, Root) else 0


def _parts(x, n):
    return (x.a, x.b) if _level(x) == n else (x, Q(0))


def _join(n, a, b):
    return Root(n, a, b) if b else a


@total_ordering
class Root:
    __slots__ = ("n", "a", "b")

    def __init__(self, n, a, b):
        self.n, self.a, self.b = n, a, b

    def __hash__(self):
        return hash((self.n, self.a, self.b))

    def __eq__(self, other):
        return self.n == _level(other) and self.a == other.a and self.b == other.b

    def __lt__(self, other):
        x = self - other if other else self
        if not _level(x):
            return x < 0
        a, b = x.a, x.b
        if not a or (a < 0) == (b < 0):
            return b < 0
        z = a * a - RAD[x.n] * b * b
        return (z > 0) == (a < 0)

    def __float__(self):
        return float(self.a) + sqrt(float(RAD[self.n])) * float(self.b)

    def __repr__(self):
        return f"({self.a!r}+{self.b!r}*{['', 'sqrt5', 'q', 'H'][self.n]})"

    def __neg__(self):
        return Root(self.n, -self.a, -self.b)

    def __abs__(self):
        return -self if self < 0 else self

    def __add__(self, other):
        if self.n < _level(other):
            return other + self
        a, b = _parts(other, self.n)
        return _join(self.n, self.a + a, self.b + b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if self.n < _level(other):
            return other * self
        if self.n > _level(other):
            if not other:
                return Q(0)
            return Root(self.n, self.a * other, self.b * other)
        a, b = self.a, self.b
        u, v = other.a, other.b
        return _join(self.n, a * u + RAD[self.n] * b * v, a * v + b * u)

    __rmul__ = __mul__

    def inverse(self):
        inv = Q(1) / (self.a * self.a - RAD[self.n] * self.b * self.b)
        return Root(self.n, self.a * inv, -self.b * inv)

    def __truediv__(self, other):
        return self * (Q(1) / other) if not _level(other) else self * other.inverse()

    def __rtruediv__(self, other):
        return self.inverse() * other

    def __pow__(self, k):
        if k < 0:
            return self.inverse() ** (-k)
        if k == 0:
            return Q(1)
        if k == 1:
            return self
        x = self ** (k // 2)
        return x * x * self if k % 2 else x * x


RAD = [None, Q(5)]
PHI = (1 + Root(1, Q(0), Q(1))) / 2
RAD.append(2 + PHI)
q = Root(2, Q(0), Q(1))  # 2 cos(18 degrees)
RAD.append(1 - PHI**2 * (2 - q))
H = Root(3, Q(0), Q(1))  # height of a unit decagonal antiprism

MODELS = {
    "Dodecahedron": (False, 1, False),
    "Icosidodecahedron": (True, 0, False),
    "J34": (True, 1, False),
    "J48": (True, 0, True),
}


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def _angles():
    x, y = Q(1), Q(0)
    for k in range(20):
        yield x, y
        x, y = (q * x - (PHI - 1) * y) / 2, ((PHI - 1) * x + q * y) / 2
    assert (x, y) == (1, 0)


TRIG = tuple(_angles())


def _point(r, k, z):
    c, s = TRIG[k % 20]
    return (r * c, r * s, z)


@lru_cache(None)
def source(name):
    rot, shift, elongated = MODELS[name]
    faces = model(rot, shift, elongated)
    coords = {}
    for j in range(10):
        if rot:
            coords[20 + j] = _point(PHI, 2 * j, H / 2 if elongated else Q(0))
            if elongated:
                coords[30 + j] = _point(PHI, 2 * j + 1, -H / 2)
        else:
            coords[20 + j] = _point(PHI**2 / q, 2 * j, (-1) ** j / (2 * q))
    for sign, start, k in [(1, 0, 0), (-1, 10, 2 * shift + int(elongated))]:
        z0 = H / 2 if elongated else Q(0)
        for i in range(5):
            ang = k + sign * 4 * i
            if rot:
                coords[start + i] = _point(PHI / q, ang - sign, sign * (z0 + PHI**2 / q))
                coords[start + 5 + i] = _point(PHI**2 / q, ang + sign, sign * (z0 + PHI / q))
            else:
                coords[start + i] = _point(PHI / q, ang, sign * PHI**3 / (2 * q))
    return faces, coords


def _augment(faces, sites):
    # Merge the triangles of the new pyramids with coplanar triangle
    # neighbors. A triangle with two marked edges loses its straight vertex.
    new = {}
    for k, j in enumerate(sites):
        v, _ = faces[j]
        for a, b in zip(v, v[1:] + v[:1]):
            if (a, b) in new:
                raise ValueError("marked pentagons share an edge")
            new[b, a] = 100 + k
    out = []
    for j, (v, w) in enumerate(faces):
        if j in sites:
            continue
        if len(v) == 5:
            out.append((v, w))
            for a, b in zip(v, v[1:] + v[:1]):
                if (a, b) in new:
                    out.append(([b, a, new[a, b]], [3] * 3))
        else:
            vs, ws = [], []
            for i, x in enumerate(v):
                y = v[(i + 1) % 3]
                n = int((v[i - 1], x) in new) + int((x, y) in new)
                if n < 2:
                    vs.append(x)
                    ws.append(3 + 3 * n)
                if (x, y) in new:
                    vs.append(new[x, y])
                    ws.append(3)
            out.append((vs, ws))
    return out


@lru_cache(None)
def _pool(name):
    """All original vertices and all potential apex locations."""
    faces, xyz = source(name)
    pent = [i for i, (v, w) in enumerate(faces) if len(v) == 5]
    coords = dict(xyz)
    for k, j in enumerate(pent):
        V = [xyz[t] for t in faces[j][0]]
        # Centroid + normal * ((1/q) / sin 72). The pyramid height is 1/q.
        norm = cross(sub(V[1], V[0]), sub(V[2], V[1]))
        tip = coords[100 + k] = tuple(
            sum(a) / 5 + 2 * b / (PHI + 2) for a, b in zip(zip(*V), norm)
        )
        assert all(dot(sub(tip, v), sub(tip, v)) == 1 for v in V)
    return pent, coords


@lru_cache(None)
def _facet(name, face, angles):
    """Test one possible facet. Store points obstructing strict support."""
    xyz = _pool(name)[1]
    V = [xyz[i] for i in face]
    N = cross(sub(V[1], V[0]), sub(V[2], V[1]))
    cos = {3: Q(1, 2), 5: (1 - PHI) / 2, 6: Q(-1, 2)}
    lengths = [2 if min(i, j) >= 100 else 1 for i, j in zip(face, face[1:] + face[:1])]
    for i, v in enumerate(V):
        w = V[(i + 1) % len(V)]
        left, right = sub(V[i - 1], v), sub(w, v)
        if dot(right, right) != lengths[i] ** 2:
            return "length"
        if dot(left, right) != lengths[i - 1] * lengths[i] * cos[angles[i]]:
            return "angle"
        # Strict convexity in the facet plane.
        if any(dot(cross(right, sub(y, v)), N) <= 0 for y in V if y != v and y != w):
            return "polygon"
    if any(dot(N, sub(v, V[0])) != 0 for v in V):
        return "planarity"
    return frozenset(i for i, v in xyz.items() if i not in face and dot(N, sub(v, V[0])) >= 0)


def checked(name, sites):
    """Return ((faces, coordinates), None) or (None, diagnostic)."""
    faces, xyz = source(name)
    pent, pool = _pool(name)
    ids = [pent[j] for j in sites]
    out = _augment(faces, ids)
    # A tip's public index is 100 + its rank within this placement.
    node = {i: i for i in xyz}
    node.update({100 + k: 100 + j for k, j in enumerate(sites)})
    coords = {i: pool[node[i]] for v, _ in out for i in v}
    live = {node[i] for i in coords}
    if len(set(coords.values())) != len(coords):
        return None, "coincident vertices"
    edges = Counter((i, j) for v, _ in out for i, j in zip(v, v[1:] + v[:1]))
    if any(i == j or edges[i, j] != 1 or edges[j, i] != 1 for i, j in edges):
        return None, "edge incidence"
    if len(coords) - len(edges) // 2 + len(out) != 2:
        return None, "Euler characteristic"
    # Each removed source vertex must be a midpoint of a double edge.
    mid = {
        tuple((a + b) / 2 for a, b in zip(coords[i], coords[j]))
        for i, j in edges
        if 100 <= i < j
    }
    if mid != {x for i, x in xyz.items() if i not in coords}:
        return None, "straight vertex"
    for v, w in out:
        key = tuple(node[i] for i in v)
        result = _facet(name, key, tuple(w))
        if isinstance(result, str):
            return None, f"{result} at {key}"
        if result & live:
            return None, f"non-strict support at {key} by {min(result & live)}"
    return (out, coords), None


def parent(name, sites):
    return checked(name, sites)[0]


def parents():
    for n in range(12):
        for name in MODELS:
            for sites in choices(name):
                if len(sites) == n:
                    ans = parent(name, sites)
                    if ans is not None:
                        yield name, sites, *ans


@lru_cache(None)
def choices(name):
    # A set of cut bases is an independent set in the pentagon adjacency
    # graph. Each corner must still touch a second pentagon after cutting.
    faces = source(name)[0]
    pent = {i: set(vs) for i, (vs, w) in enumerate(faces) if len(vs) == 5}
    degree = Counter(x for vs in pent.values() for x in vs)
    eligible = [i for i, vs in pent.items() if all(degree[v] >= 2 for v in vs)]
    assert len(pent) == 12
    ids = {i: j for j, i in enumerate(pent)}
    group = [perm for _, perm, _ in symmetries(faces)]
    out = []
    for u in range(len(eligible) + 1):
        count = covered = 0
        for sites in combinations(eligible, u):
            if any(len(pent[i] & pent[j]) > 1 for i, j in combinations(sites, 2)):
                continue
            count += 1
            orbit = {tuple(sorted(g[i] for i in sites)) for g in group}
            if sites == min(orbit):
                covered += len(orbit)
                out.append(tuple(ids[i] for i in sites))
        assert covered == count
    return tuple(out)


if __name__ == "__main__":
    for name in MODELS:
        valid = Counter()
        rejected = Counter()
        for sites in choices(name):
            if len(sites) == 12:
                continue
            obj, error = checked(name, sites)
            if error:
                print(name, sites, error)
                rejected[len(sites)] += 1
            else:
                valid[len(sites)] += 1
        print(name, sum(valid.values()), "valid", dict(valid), "rejected", dict(rejected))
