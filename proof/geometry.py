"""Produce numerical centers for exact geometric certificates.

No numerical outcome excludes a map. The checker must separately prove
existence and strict support using the integer centers returned here.
"""

from decimal import Context, Decimal as D, ROUND_HALF_EVEN, localcontext
from itertools import combinations


SCALE = 10**8


def _solve(rows):
    """Gauss-Jordan elimination on an augmented decimal matrix."""
    n = len(rows)
    for j in range(n):
        pivot = max(range(j, n), key=lambda i: abs(rows[i][j]))
        rows[j], rows[pivot] = rows[pivot], rows[j]
        d = rows[j][j]
        if not d:
            raise ArithmeticError("Singular system in witness search")
        rows[j] = [x / d for x in rows[j]]
        for i in range(n):
            factor = rows[i][j]
            if i != j and factor:
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def _start(neighbors):
    """Fix an equilateral boundary, average the interior, then lift to a sphere."""
    half, h = D("0.5"), D(3).sqrt() / 6
    boundary = [(-half, -h), (half, -h), (D(0), 2 * h)]
    rows = []
    for i in range(3, len(neighbors)):
        adj = neighbors[i]
        row = [D(len(adj) if i == j else -int(j in adj))
               for j in range(3, len(neighbors))]
        for axis in (0, 1):
            row.append(sum((boundary[j][axis] for j in adj if j < 3), D(0)))
        rows.append(row)

    points = [[D(0)] * 3, [D(1), D(0), D(0)], [half, 3 * h, D(0)]]
    for x, y in _solve(rows):
        # Inverse stereographic projection from height -1/3. The scale
        # equals one on the boundary circle of squared radius 1/3.
        s = 4 / (1 + 9 * (x * x + y * y))
        points.append([half + s * x, h + s * y, (s - 1) / 3])
    return points


def unit_witness(triangles):
    """Return integer coordinates in units of 1/SCALE for a triangular sphere.

    Vertices are indexed from zero and 0, 1, 2 must bound a face. Fix vertex
    zero at the origin, one on the x-axis and two in the xy-plane. This leaves
    3V - 6 variables, exactly one per edge. Newton iteration only proposes
    a rational center for the checker. Any failure leaves the case open.
    """
    faces = [tuple(sorted(f)) for f in triangles]
    if (0, 1, 2) not in faces:
        raise ValueError("A triangular face labelled 0, 1, 2 is required")
    edges = sorted({edge for f in faces for edge in combinations(f, 2)})
    n = max(j for i, j in edges) + 1
    if len(edges) != 3 * n - 6:
        raise ValueError("Incorrect triangular sphere edge count")
    neighbors = [set() for _ in range(n)]
    for i, j in edges:
        neighbors[i].add(j)
        neighbors[j].add(i)

    free = [(i, k) for i in range(n) for k in range(min(i, 3))]
    with localcontext(Context(prec=40, rounding=ROUND_HALF_EVEN)):
        points = _start([sorted(adj) for adj in neighbors])
        for _ in range(32):
            # Solve DF * step = -F for F_ij = |p_i - p_j|^2 - 1.
            rows = []
            for i, j in edges:
                d = [x - y for x, y in zip(points[i], points[j])]
                row = [2 * d[k] * ((v == i) - (v == j)) for v, k in free]
                rows.append(row + [1 - sum(x * x for x in d)])
            if max(abs(row[-1]) for row in rows) < D("1e-24"):
                return [[round(x * SCALE) for x in p] for p in points]
            for (i, k), (step,) in zip(free, _solve(rows), strict=True):
                points[i][k] += step
    raise ArithmeticError("Unit-edge witness search did not converge")
