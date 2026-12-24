"""Numerical discovery of candidate metric, placement and visibility witnesses.

The affine system depends only on the ordered nontriangular faces and
vertex count. Cache its numerical basis and chord rows, never the verdicts.
Rejection requires integer checks in certificates.py or placement.py.
"""

from collections import OrderedDict
from itertools import combinations, combinations_with_replacement

import numpy as np
from scipy import sparse
from scipy.linalg import null_space, qr, svd
from scipy.optimize import linprog

from .certificates import (
    S,
    T,
    chord,
    distance_bound,
    fingerprint,
    key,
    verify,
    verify_linear,
    verify_psd,
)


def finite(array):
    """Skip the proposed route on any nonfinite numerical ingredient."""
    if not np.all(np.isfinite(array)):
        raise ArithmeticError("nonfinite numerical proposal")
    return array


class ArrayCache:
    """Bound array storage and entry count; eviction only costs recomputation."""

    def __init__(self, byte_limit, entry_limit):
        self.byte_limit = byte_limit
        self.entry_limit = entry_limit
        self.size = 0
        self.data = OrderedDict()

    def get(self, key):
        item = self.data.get(key)
        if item is not None:
            self.data.move_to_end(key)
            return item[0]
        return None

    def put(self, key, value):
        size = sum(x.nbytes for x in value if isinstance(x, np.ndarray))
        if size > self.byte_limit or self.entry_limit <= 0:
            return
        if key in self.data:
            self.size -= self.data.pop(key)[1]
        while self.data and (
            self.size + size > self.byte_limit or len(self.data) >= self.entry_limit
        ):
            self.size -= self.data.popitem(last=False)[1][1]
        self.data[key] = (value, size)
        self.size += size


class Builder:
    def __init__(self, kernel_bytes=16 * 1024 * 1024, block_bytes=48 * 1024 * 1024):
        self.kernels = ArrayCache(kernel_bytes, 128)
        self.blocks = ArrayCache(block_bytes, 4096)
        self.serial = 0

    def __call__(self, faces):
        n = max(v for f in faces for v in f) + 1
        # Exact row order and labels matter. No isomorphism assumptions.
        key = (n, tuple(tuple(f) for f in faces if len(f) > 3))
        kernel = self.kernels.get(key)
        if kernel is None:
            rows = []
            for f in key[1]:
                a = 1 + 2 * np.cos(2 * np.pi / len(f))
                for k in range(len(f) - 3):
                    row = np.zeros(n)
                    for j, c in enumerate((-1, a, -a, 1)):
                        row[f[k + j]] = c
                    rows.append(row[1:])
            A = np.array(rows).reshape((-1, n - 1))
            B = finite(null_space(A, rcond=1e-11))
            d = B.shape[1]
            P = np.vstack((np.zeros((1, d)), B))
            pairs = list(combinations_with_replacement(range(d), 2))
            u = np.array([p[0] for p in pairs], dtype=int)
            v = np.array([p[1] for p in pairs], dtype=int)
            multiplier = np.where(u == v, 1, 2)
            self.serial += 1
            kernel = (A, B, P, u, v, multiplier, self.serial)
            for array in kernel[:-1]:
                array.flags.writeable = False
            self.kernels.put(key, kernel)
        A, B, P, u, v, multiplier, token = kernel
        blocks, bounds, equations = [], [], []
        for fi, face in enumerate(faces):
            f = tuple(face)
            # Unique tokens prevent using a block with a different basis, even
            # after the corresponding affine system was evicted/reconstructed.
            blockkey = (token, f)
            block = self.blocks.get(blockkey)
            if block is None:
                ij = np.array(list(combinations(range(len(f)), 2)), dtype=int)
                vertices = np.array(f)
                delta = P[vertices[ij[:, 0]]] - P[vertices[ij[:, 1]]]
                C = delta[:, u] * delta[:, v] * multiplier
                b = (np.sin(np.pi * (ij[:, 1] - ij[:, 0]) / len(f)) / np.sin(np.pi / len(f))) ** 2
                block = (C, b, ij)
                for array in block:
                    array.flags.writeable = False
                self.blocks.put(blockkey, block)
            C, b, ij = block
            blocks.append(C)
            bounds.append(b)
            equations.extend((fi, int(i), int(j)) for i, j in ij)
        return (
            A,
            B,
            np.concatenate(blocks),
            np.concatenate(bounds),
            equations,
            list(zip(map(int, u), map(int, v))),
        )


build = Builder()


def _matrix(faces, eq, lam, n):
    M = np.zeros((n, n))
    for coefficient, (fi, i, j) in zip(lam, eq):
        u, v = faces[fi][i] - 1, faces[fi][j] - 1
        for a, c, sgn in ((u, u, 1), (v, v, 1), (u, v, -1), (v, u, -1)):
            if a >= 0 and c >= 0:
                M[a, c] += sgn * coefficient / T

    return M


def quantize(matrix):
    return [[int(round(float(v) * T)) for v in row] for row in matrix]


def linear(faces):
    A, B, C, b, eq, _ = build(faces)
    x = np.linalg.lstsq(C, b, rcond=1e-10)[0]
    residual = finite(C @ x - b)
    magnitude = float(np.max(abs(residual)))
    if magnitude < 1e-6:
        return dict(excluded=False, residual=magnitude)
    residual /= max(abs(residual))
    lam = [int(round(float(v) * T)) for v in residual]

    n = B.shape[0]
    M = _matrix(faces, eq, lam, n)
    inv = np.linalg.pinv(A, rcond=1e-11)
    Y = finite(inv.T @ M @ (np.eye(n) - 0.5 * inv @ A))
    weights = quantize(Y)
    certificate = dict(format="bounded-linear-metric-1", input_sha256=fingerprint(faces), Y=weights)
    certificate["lambda"] = lam
    verified = verify_linear(faces, certificate)
    return dict(
        excluded=verified is not None,
        residual=magnitude,
        certificate=certificate if verified else None,
        verification=verified,
    )


def psd(faces):
    """Use at most 100 Clarabel iterations. Only the verified dual proves rejection."""
    import clarabel

    A, B, _, b, eq, _ = build(faces)
    n, d = B.shape
    if not d:
        return dict(
            excluded=False,
            reason="zero dimension",
            applicable=False,
            resource_limited=False,
            resource_reasons=[],
        )
    P = np.vstack((np.zeros((1, d)), B))
    pairs = [(i, j) for j in range(d) for i in range(j + 1)]
    columns = []
    for fi, i, j in eq:
        v = P[faces[fi][i]] - P[faces[fi][j]]
        columns.append([v[a] * v[c] * (1 if a == c else np.sqrt(2)) for a, c in pairs])
    columns = np.array(columns).T
    count = len(eq)
    identity = np.array([1.0 if i == j else 0.0 for i, j in pairs])
    conic_a = sparse.vstack(
        [
            -sparse.csc_matrix(columns),
            sparse.eye(count, format="csc"),
            -sparse.eye(count, format="csc"),
        ],
        format="csc",
    )
    conic_b = np.concatenate([-identity, np.full(2 * count, 10000.0)])

    allowance = 100
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_iter = allowance
    settings.time_limit = float("inf")
    solution = clarabel.DefaultSolver(
        sparse.csc_matrix((count, count)),
        b,
        conic_a,
        conic_b,
        [clarabel.PSDTriangleConeT(d), clarabel.NonnegativeConeT(2 * count)],
        settings,
    ).solve()
    status = str(solution.status)
    iterations = getattr(solution, "iterations", None)
    limit_reason = {"MaxIterations": "iteration_limit", "MaxTime": "time_limit"}.get(status)
    result = dict(
        excluded=False,
        dimension=d,
        status=status,
        iterations=iterations,
        max_iterations=allowance,
        attempt_iterations=allowance,
        solver_attempts=[dict(status=status, allowance=allowance, iterations=iterations)],
        native_iteration_ceiling=(1 << 32) - 1,
        resource_limited=limit_reason is not None,
        resource_reasons=[limit_reason] if limit_reason else [],
    )
    if limit_reason:
        result.update(reason=limit_reason, filtering_complete=False)
    elif status in (
        "NumericalError",
        "InsufficientProgress",
        "CallbackTerminated",
        "Unsolved",
    ):
        result.update(reason="solver_incomplete", filtering_complete=False)
    # Even a limited solve can yield a valid, independently replayed proof.
    if solution.x is not None and np.isfinite(solution.obj_val) and solution.obj_val < -1e-6:
        value = finite(np.array(solution.x))
        amplitude = np.max(abs(value))
        if amplitude == 0:
            return result
        lam = [int(round(float(v) * T)) for v in value / amplitude]
        M = _matrix(faces, eq, lam, n)
        inv = np.linalg.pinv(A, rcond=1e-11)
        Y = finite(inv.T @ M @ (np.eye(n) - 0.5 * inv @ A))
        eigen, vectors = np.linalg.eigh(finite(B.T @ M @ B))
        F = finite(np.diag(np.sqrt(np.maximum(eigen, 0))) @ vectors.T @ B.T)
        certificate = dict(
            format="bounded-psd-metric-1",
            input_sha256=fingerprint(faces),
            Y=quantize(Y),
            F=quantize(F),
        )
        certificate["lambda"] = lam
        verified = verify_psd(faces, certificate)
        result.update(
            excluded=verified is not None,
            certificate=certificate if verified else None,
            verification=verified,
        )
    return result


def distance_proof(faces, pair, coeff, eq, inv, factor):
    """Recover rational multipliers for the requested squared distance."""
    lam = [int(round(float(v) * T)) for v in coeff]
    M = _matrix(faces, eq, lam, len(factor))
    u, v = pair
    u -= 1
    v -= 1
    for a, z, sgn in ((u, u, -1), (v, v, -1), (u, v, 1), (v, u, 1)):
        if a >= 0 and z >= 0:
            M[a, z] += sgn
    Y = finite(inv.T @ M @ factor)
    proof = dict(input_sha256=fingerprint(faces), vertices=list(pair), Y=quantize(Y))
    proof["lambda"] = lam
    return proof


# Forced distances and rank obstructions.


def minor_subsets(vertex_count, pivot):
    """Check pivot minors first. Enumerate all subsets for up to eight neighbors."""
    for size in (2, 3, 4):
        if vertex_count < size:
            continue
        yield tuple(sorted(pivot[:size]))
        if vertex_count <= 8:
            yield from combinations(range(vertex_count), size)


class DistanceProposals:
    """Identify candidate forced distances by projection onto the chord equations.

    A small residual only nominates the pair. Its interval is obtained by
    replaying integer multipliers against the original face equations.
    """

    def __init__(self, faces):
        self.faces = faces
        self.verified = {}
        A, B, C, self.targets, self.equations, pairs = build(faces)
        n, self.dimension = B.shape
        self.indices = {}
        if not self.dimension:
            return
        P = np.vstack((np.zeros((1, self.dimension)), B))
        edges = list(combinations(range(n + 1), 2))
        delta = np.array([P[u] - P[v] for u, v in edges])
        Q = np.array([delta[:, u] * delta[:, v] * (1 if u == v else 2) for u, v in pairs]).T
        self.coeff = finite(Q @ np.linalg.pinv(C, rcond=1e-10))
        error = np.max(abs(finite(self.coeff @ C - Q)), axis=1)
        self.indices = {pair: i for i, pair in enumerate(edges) if error[i] < 1e-8}
        self.inv = np.linalg.pinv(A, rcond=1e-11)
        self.factor = np.eye(n) - 0.5 * self.inv @ A

    def proof(self, pair):
        row = self.coeff[self.indices[pair]]
        return distance_proof(self.faces, pair, row, self.equations, self.inv, self.factor)


class ForcedDistances(dict):
    """Each seed starts from the face chords, then asks for certified bounds."""

    def __init__(self, model, initial):
        super().__init__(initial)
        self.model = model

    def __missing__(self, pair):
        model = self.model
        if pair not in model.verified:
            model.verified[pair] = distance_bound(model.faces, model.proof(pair))
        self[pair] = model.verified[pair]
        return self[pair]


def check(faces):
    model = DistanceProposals(faces)
    d = model.dimension
    if not d:
        return dict(excluded=False, reason="zero dimension", applicable=False)
    n = max(map(max, faces)) + 1
    values = finite(model.coeff @ model.targets)
    forced = {pair: float(values[i]) for pair, i in model.indices.items()}
    original = {}
    for f in faces:
        for i, j in combinations(range(len(f)), 2):
            k = key(f[i], f[j])
            original[k] = chord(len(f), j - i)
            forced[k] = sum(original[k]) / (2 * S)

    cache = {}

    def cert_for(pair):
        if pair not in cache:
            cache[pair] = model.proof(pair)
        return cache[pair]

    def propose(vertices, kind):
        certificates = [cert_for(k) for k in combinations(sorted(vertices), 2) if k not in original]
        proof = dict(
            format="forced-distance-minor-1",
            vertices=list(vertices),
            kind=kind,
            distances=certificates,
        )
        if verify(faces, proof):
            return dict(excluded=True, kind=kind, certificate=proof, dimension=d)

    for pair, value in forced.items():
        if value < -1e-5:
            r = propose(pair, "negative-distance")
            if r:
                return r
    # Principal Gram minors around each anchor; pivoting proposes large witnesses.
    # A successful proof uses only the handful of forced distances in that witness.
    tested = set()
    attempts = 0
    adjacency = [set() for _ in range(n)]
    for u, v in forced:
        adjacency[u].add(v)
        adjacency[v].add(u)
    cliques = []
    for a in range(n):
        remaining = set(adjacency[a])
        clique = [a]
        while remaining:
            u = max(remaining, key=lambda v: len(remaining & adjacency[v]))
            clique.append(u)
            remaining &= adjacency[u]
        if len(clique) >= 3:
            cliques.append(clique)

    for clique in cliques:
        anchor = clique[0]
        vs = clique[1:]
        G = np.array(
            [
                [
                    forced[key(anchor, u)]
                    if u == v
                    else (forced[key(anchor, u)] + forced[key(anchor, v)] - forced[key(u, v)]) / 2
                    for v in vs
                ]
                for u in vs
            ]
        )
        _, _, pivot = qr(G, pivoting=True)
        for subset in minor_subsets(len(vs), pivot):
            vertices = (anchor,) + tuple(vs[i] for i in subset)
            k = tuple(sorted(vertices))
            if k in tested:
                continue
            tested.add(k)
            attempts += 1
            minor = G[np.ix_(subset, subset)]
            det = float(np.linalg.det(minor))
            threshold = 1e-7 * max(1.0, float(np.max(abs(minor)))) ** len(subset)
            if (len(subset) == 4 and abs(det) > threshold) or det < -threshold:
                r = propose(vertices, "spatial-rank" if len(subset) == 4 else "psd-minor")
                if r:
                    return r

    return dict(
        excluded=False,
        reason="not_excluded",
        dimension=d,
        forced_distances=len(forced),
        minor_tests=attempts,
    )


# Numerical proposals for partial placements.


class AffineProposals:
    """Propose linear combinations recovering missing vertices from placed ones."""

    def __init__(self, n, rows):
        self.n = n
        self.A = np.zeros((len(rows), n))
        for i, row in enumerate(rows):
            for j, (a, b) in row.items():
                self.A[i, j] = (a + b) / (2 * S)

    def coefficients(self, labels):
        units = np.eye(self.n)[list(labels)]
        matrix = np.vstack((self.A, units))
        try:
            inverse = np.linalg.pinv(matrix, rcond=1e-11)
        except np.linalg.LinAlgError:
            # Retry with the QR-based LAPACK driver.
            try:
                left, values, right = svd(matrix, full_matrices=False, lapack_driver="gesvd")
            except np.linalg.LinAlgError:
                return
            keep = values > 1e-11 * values[0]
            inverse = (right[keep].T / values[keep]) @ left[:, keep].T
        projection = finite(finite(inverse) @ matrix)
        identity = np.eye(self.n)
        placed = set(labels)
        for v in range(self.n):
            if v in placed or np.max(abs(projection[v] - identity[v])) > 1e-8:
                continue
            yield v, [int(round(float(x) * T)) for x in inverse[v]]


def kernel_weights(normals, rhs, n, sign):
    """Propose nonnegative multipliers for a single orientation of the face planes."""

    def midpoint(a):
        return (a[0] + a[1]) / (2 * S)

    N = np.array([[midpoint(x) for x in row] for row in normals])
    b = np.array([midpoint(x) for x in rhs])
    norms = np.linalg.norm(N, axis=1)
    if not np.all(np.isfinite(norms)) or not np.all(np.isfinite(b)):
        raise ArithmeticError("nonfinite star-kernel proposals")
    if np.any(norms < 1e-8):
        return None
    # Wide coordinate enclosures can put the midpoint of the offset far
    # outside the coordinate box. Scale the whole row, including its offset,
    # to keep finite input in the numerical LP's accepted coefficient range.
    # Any positive row scaling preserves the zero-margin feasible set.
    scales = np.maximum(norms, np.abs(b))
    fit = linprog(
        [0, 0, 0, -1],
        A_ub=np.column_stack((sign * N / scales[:, None], np.ones(len(N)))),
        b_ub=sign * b / scales,
        bounds=[(-n, n)] * 3 + [(None, None)],
        method="highs",
    )
    # This bounded-centre LP is always feasible (take margin sufficiently
    # negative) and has a finite optimal margin. A failed solve is neither
    # evidence for a kernel nor a usable exclusion proposal.
    if not fit.success or fit.status != 0:
        raise ArithmeticError(
            "star-kernel LP failed: status=" + str(fit.status) + "; " + str(fit.message)
        )
    if np.shape(fit.x) != (4,) or not np.all(np.isfinite(fit.x)):
        raise ArithmeticError("star-kernel LP returned invalid coordinates")
    if fit.x[3] >= -1e-7:
        return None
    if np.shape(fit.ineqlin.marginals) != (len(normals),) or not np.all(
        np.isfinite(fit.ineqlin.marginals)
    ):
        raise ArithmeticError("star-kernel LP returned invalid dual multipliers")
    return [
        max(0, int(round(float(-x / scale_factor) * T)))
        for x, scale_factor in zip(fit.ineqlin.marginals, scales)
    ]
