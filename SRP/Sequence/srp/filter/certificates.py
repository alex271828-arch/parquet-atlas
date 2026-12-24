"""Integer interval proofs of metric obstructions, independent of the solver.

An endpoint is an integer in units of 1/S. A proposed rational multiplier
is an integer in units of 1/T. All bounds here are obtained from face cycles
and the supplied integers, without a numerical optimizer.
"""

import ctypes
import hashlib
import json
import sys
from array import array
from collections import deque
from functools import lru_cache
from itertools import chain, combinations, permutations
from math import isqrt
from pathlib import Path

from srp.native import library

from .folds import cos_bounds, pi_bounds

S = 1 << 70
T = 1 << 40


def ceildiv(a, b):
    return -((-a) // b)


@lru_cache(None)
def cosine(n, k):
    k = min(k % n, (-k) % n)
    if not k:
        return (S, S)
    if 2 * k == n:
        return (-S, -S)
    lo, hi = pi_bounds()
    assert 2 * k * hi / n < lo
    lower = cos_bounds(2 * k * hi / n)[0]
    upper = cos_bounds(2 * k * lo / n)[1]
    return lower.numerator * S // lower.denominator, ceildiv(upper.numerator * S, upper.denominator)


@lru_cache(None)
def chord(n, k):
    k = min(k % n, (-k) % n)
    if k == 0:
        return 0, 0
    if k == 1:
        return S, S
    c = cosine(n, k)
    a = (S - c[1], S - c[0])
    c = cosine(n, 1)
    b = (S - c[1], S - c[0])
    return a[0] * S // b[1], ceildiv(a[1] * S, b[0])


def fingerprint(faces):
    return hashlib.sha256(json.dumps(faces, separators=(",", ":")).encode()).hexdigest()


def distances(faces):
    n = max(v for f in faces for v in f) + 1
    adj = [set() for _ in range(n)]
    for f in faces:
        for a, b in zip(f, f[1:] + f[:1]):
            adj[a].add(b)
            adj[b].add(a)
    dist = [None] * n
    dist[0] = 0
    q = deque([0])
    while q:
        a = q.popleft()
        for b in adj[a]:
            if dist[b] is None:
                dist[b] = dist[a] + 1
                q.append(b)
    assert all(v is not None for v in dist)
    return dist[1:]


def affine_rows(faces, *, anchored=True):
    """Consecutive vertices satisfy -p0 + a*p1 - a*p2 + p3 = 0.

    For metric certificates put vertex 0 at the origin and drop its column.
    A placement may fix any origin, so it uses the full rows.
    """
    offset = 1 if anchored else 0
    result = []
    for f in faces:
        co = cosine(len(f), 1)
        a = S + 2 * co[0], S + 2 * co[1]
        for k in range(len(f) - 3):
            row = {}
            for j, value in enumerate(((-S, -S), a, (-a[1], -a[0]), (S, S))):
                v = f[k + j] - offset
                if v >= 0:
                    row[v] = value
            result.append(row)
    return result


def _weights(faces, certificate):
    """Bind the integer multipliers to the labelled faces and their affine rows."""
    if certificate["input_sha256"] != fingerprint(faces):
        raise ValueError("input mismatch")
    n = max(map(max, faces))
    A = affine_rows(faces)
    lam, Y = certificate["lambda"], certificate["Y"]
    if len(Y) != len(A) or any(len(r) != n for r in Y):
        raise ValueError("wrong shape of affine multipliers")
    if any(type(v) is not int for v in lam) or any(type(v) is not int for r in Y for v in r):
        raise ValueError("nonintegral multiplier")
    return n, A, lam, Y


def _residual(faces, n, A, lam, Y, *, factor=None, target=None):
    """Bound the difference between a weighted chord sum and a target.

    Write X for vertex coordinates with vertex 0 removed, H = X X' and
    M for the matrix representing the weighted sum of squared chords.
    The target matrix B represents zero, a distance, or a square F'F.
    We bound the residual E = M - B - A'Y - Y'A. Since A X = 0, the
    difference of the two scalar expressions equals trace(H E).
    The graph distances h from vertex 0 give |H_ij| <= h_i h_j.

    The common denominator is S*T for linear and distance certificates,
    and S*T*T when squaring the proposed factor.
    """
    unit = T if factor is not None else 1
    low = [[0] * n for _ in range(n)]
    high = [[0] * n for _ in range(n)]
    if target is not None:
        u, v = target
        for x, y, sgn in (
            (u - 1, u - 1, -1),
            (v - 1, v - 1, -1),
            (u - 1, v - 1, 1),
            (v - 1, u - 1, 1),
        ):
            if x >= 0 and y >= 0:
                low[x][y] += sgn * S * T
                high[x][y] += sgn * S * T

    leftlo = lefthi = 0
    k = 0
    for f in faces:
        for i, j in combinations(range(len(f)), 2):
            coefficient = lam[k] * unit
            k += 1
            a, b = chord(len(f), j - i)
            leftlo += min(a * coefficient, b * coefficient)
            lefthi += max(a * coefficient, b * coefficient)
            u, v = f[i] - 1, f[j] - 1
            for x, y, sgn in ((u, u, 1), (v, v, 1), (u, v, -1), (v, u, -1)):
                if x >= 0 and y >= 0:
                    low[x][y] += sgn * coefficient * S
                    high[x][y] += sgn * coefficient * S
    if k != len(lam):
        raise ValueError("wrong number of chord multipliers")
    for row, weights in zip(A, Y):
        for i, (a, b) in row.items():
            for j, y in enumerate(weights):
                if not y:
                    continue
                lo, hi = min(a * y, b * y) * unit, max(a * y, b * y) * unit
                low[i][j] -= hi
                high[i][j] -= lo
                low[j][i] -= hi
                high[j][i] -= lo
    if factor is not None:
        for i in range(n):
            for j in range(n):
                value = sum(row[i] * row[j] for row in factor) * S
                low[i][j] -= value
                high[i][j] -= value
    bounds = distances(faces)
    error = sum(
        max(abs(low[i][j]), abs(high[i][j])) * bounds[i] * bounds[j]
        for i in range(n)
        for j in range(n)
    )
    return leftlo - error, lefthi + error


def verify_linear(faces, certificate):
    """A certified interval disjoint from zero contradicts the linear identity."""
    try:
        if certificate["format"] != "bounded-linear-metric-1":
            return None
        lo, hi = _residual(faces, *_weights(faces, certificate))
        gap = max(lo, -hi)
        return dict(gap_numerator=gap, denominator=S * T) if gap > 0 else None
    except (ValueError, KeyError, IndexError, TypeError, AssertionError):
        return None


def verify_psd(faces, certificate):
    """A strictly negative upper bound on ||F X||² contradicts positivity."""
    try:
        if certificate["format"] != "bounded-psd-metric-1":
            return None
        n, A, lam, Y = _weights(faces, certificate)
        F = certificate["F"]
        if any(len(r) != n or any(type(v) is not int for v in r) for r in F):
            return None
        _, hi = _residual(faces, n, A, lam, Y, factor=F)
        return dict(gap_numerator=-hi, denominator=S * T * T) if hi < 0 else None
    except (ValueError, KeyError, IndexError, TypeError, AssertionError):
        return None


def distance_bound(faces, certificate):
    """Return outward integer bounds on a single squared distance in units of 1/S."""
    n, A, lam, Y = _weights(faces, certificate)
    u, v = certificate["vertices"]
    if type(u) is not int or type(v) is not int or not 0 <= u < v <= n:
        raise ValueError("invalid target pair")
    if 24 <= n <= 256:
        result = native_bound(faces, u, v, lam, Y)
        if result is not None:
            return result
    lo, hi = _residual(faces, n, A, lam, Y, target=(u, v))
    return lo // T, ceildiv(hi, T)


# Accelerated distance bounds with arbitrary-precision fallback.


@lru_cache(1)
def native():
    fn = library(Path(__file__).parent / "distance.cpp").srp_distance_bound
    num, ptr = ctypes.c_int, ctypes.c_void_p
    fn.argtypes = (num, num, num, ptr, num, ptr, num, num, ptr)
    fn.restype = num
    return fn


@lru_cache(maxsize=16)
def _geometry(faces):
    """Pack the original exact hop bounds, chords and affine rows once per map."""
    hops = distances(faces)
    data = array("q", hops)

    def term(i, j, interval):
        lo, hi = interval
        data.extend((i, j, *divmod(lo, 1 << 60), *divmod(hi, 1 << 60)))

    for f in faces:
        for i, j in combinations(range(len(f)), 2):
            term(f[i], f[j], chord(len(f), j - i))
    chords = (len(data) - len(hops)) // 6
    rows = affine_rows(faces)
    for r, row in enumerate(rows):
        for i, interval in row.items():
            term(r, i, interval)
    return data, len(hops), chords, len(rows)


def native_bound(faces, u, v, lam, Y):
    """Return the reference endpoints, or None for arbitrary-precision fallback."""
    if (S, T) != (1 << 70, 1 << 40) or type(u) is not int or type(v) is not int:
        return None
    fn = native()
    if array("q").itemsize != 8:
        return None
    try:
        geometry, n, chords, rows = _geometry(tuple(map(tuple, faces)))
        if not (
            0 <= u < v <= n <= 256
            and 1 <= chords <= 65536
            and rows <= 4096
            and len(geometry) < 1 << 30
            and len(lam) == chords
            and len(Y) == rows
        ):
            return None
        weights = array("q", lam)
        weights.extend(chain.from_iterable(Y))
        if len(weights) != chords + rows * n:
            return None
        result = ctypes.create_string_buffer(32)
        ok = fn(
            n,
            u,
            v,
            geometry.buffer_info()[0],
            len(geometry),
            weights.buffer_info()[0],
            chords,
            rows,
            result,
        )
        if ok != 1:
            return None
        lo = int.from_bytes(result.raw[:16], sys.byteorder, signed=True)
        hi = int.from_bytes(result.raw[16:], sys.byteorder, signed=True)
        if lo <= hi:
            return lo // T, ceildiv(hi, T)
    except (ArithmeticError, TypeError, ValueError, ctypes.ArgumentError):
        pass
    return None


# Interval vectors for minors and trilateration.


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, b):
    z = [x * y for x in a for y in b]
    return min(z) // S, ceildiv(max(z), S)


def half(a):
    return a[0] // 2, ceildiv(a[1], 2)


def key(a, b):
    return tuple(sorted((a, b)))


ZERO = (0, 0)
ONE = (S, S)


def neg(a):
    return -a[1], -a[0]


def scale(a, k):
    return (a[0] * k, a[1] * k) if k >= 0 else (a[1] * k, a[0] * k)


def square(a):
    vals = (a[0] * a[0], a[1] * a[1])
    return (0 if a[0] <= 0 <= a[1] else min(vals) // S, ceildiv(max(vals), S))


def divide(a, b):
    if b[0] <= 0:
        raise ArithmeticError("uncertain denominator")
    vals = [(x * S, y) for x in a for y in b]
    return min(x // y for x, y in vals), max(ceildiv(x, y) for x, y in vals)


def root(a):
    if a[1] < 0:
        raise ArithmeticError("negative radicand")
    lo = isqrt(max(0, a[0]) * S)
    hi = isqrt(max(0, a[1]) * S)
    if hi * hi < max(0, a[1]) * S:
        hi += 1
    return lo, hi


def vadd(a, b):
    return tuple(add(x, y) for x, y in zip(a, b))


def vsub(a, b):
    return tuple(sub(x, y) for x, y in zip(a, b))


def vmul(a, s):
    return tuple(mul(x, s) for x in a)


def dot(a, b):
    total = ZERO
    for x, y in zip(a, b):
        total = add(total, mul(x, y))
    return total


def norm(a):
    total = ZERO
    for x in a:
        total = add(total, square(x))
    return total


def cross(a, b):
    return (
        sub(mul(a[1], b[2]), mul(a[2], b[1])),
        sub(mul(a[2], b[0]), mul(a[0], b[2])),
        sub(mul(a[0], b[1]), mul(a[1], b[0])),
    )


def disjoint(a, b):
    return a[1] < b[0] or b[1] < a[0]


# Gram minors reconstructed from certified squared distances.


def determinant(matrix):
    total = (0, 0)
    n = len(matrix)
    for p in permutations(range(n)):
        term = (S, S)
        for i, j in enumerate(p):
            term = mul(term, matrix[i][j])
        if sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n)) % 2:
            total = sub(total, term)
        else:
            total = add(total, term)
    return total


def verify(faces, proof):
    """Check a negative squared distance or a forbidden principal Gram minor."""
    # A nonzero determinant can prove a rank obstruction only for a
    # Gram matrix with at least four rows (an anchor and four neighbors).
    vertices = proof["vertices"]
    kind = proof["kind"]
    sizes = {"negative-distance": (2,), "spatial-rank": (5,), "psd-minor": (3, 4)}
    if (
        len(vertices) not in sizes.get(kind, ())
        or len(set(vertices)) != len(vertices)
        or any(type(v) is not int or not 0 <= v <= max(map(max, faces)) for v in vertices)
    ):
        return False
    D = {}
    for f in faces:
        for i, j in combinations(range(len(f)), 2):
            D[key(f[i], f[j])] = chord(len(f), j - i)
    for cert in proof["distances"]:
        D[tuple(cert["vertices"])] = distance_bound(faces, cert)
    if kind == "negative-distance":
        return D[tuple(vertices)][1] < 0
    a = vertices[0]
    vs = vertices[1:]
    matrix = [
        [
            D[key(a, u)] if u == v else half(sub(add(D[key(a, u)], D[key(a, v)]), D[key(u, v)]))
            for v in vs
        ]
        for u in vs
    ]
    lo, hi = determinant(matrix)
    return hi < 0 if kind == "psd-minor" else (lo > 0 or hi < 0)
