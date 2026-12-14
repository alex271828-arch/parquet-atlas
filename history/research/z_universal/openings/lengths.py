"""Exact length compatibility of inverse contractions in pass Z.

All parent edges have positive length at the limit. Thus we need only a
signed increment on each and a positive increment on each new (zero) edge.
Any such solution, scaled down enough, preserves the old strict lengths.
Each strip has equal legs, so one variable suffices per strip component.

For a parent edge use the shorter increment when a trapezoidal strip
duplicates it. Its longer copy has an extra +z. Truncating a unit
triangle at one corner by a short base z makes its two incident sides
shorter by z than its opposite side. Therefore add +z to those two
sides in the original face equations, equivalently -z to the opposite
side. This gives M x + B z = 0 with the same M for every opening.

Lift all entries to pairs of rationals in 1,t where t=(sqrt(5)-1)/2.
The computations test positivity of both coordinates of each z. This
is equivalent to real positivity: approximate any real solution by a
nearby solution over Q(t) using a kernel basis, then multiply the whole
vector by (1+t)^N. At the positive embedding every required coordinate
grows and its conjugate tends to zero, so both rational coefficients
become positive. The reverse implication follows from t > 0.

The left kernel of M eliminates x once per parent. A rational phase I
simplex with integer row operations decides strict positivity on the
remaining columns. The certificate records either a positive vector
or a separating row. Angular and combinatorial validity of the opening
and the parent metric are preconditions checked elsewhere.
"""

from functools import lru_cache
from math import gcd, lcm

from flint import fmpz_mat


def _coefficients(word):
    """Two rows of coefficients (a,b) for the edge after each corner."""
    n = len(word)
    if word == (5,) * 5:
        # Unit edge directions 1,w,...,w^4 expressed in the basis 1,w
        # for w=exp(2 pi i/5), with w^2=t*w-1.
        return (
            ((1, 0), (0, 0), (-1, 0), (0, -1), (0, 1)),
            ((0, 0), (1, 0), (0, 1), (0, -1), (-1, 0)),
        )
    if word == (3,) * 3:
        terms = ((0, 1), (0, 2))
    elif word in ((4,) * 4, (3, 6) * 2, (6, 3) * 2):
        terms = ((0, 2), (1, 3))
    elif sorted(word) == [3, 3, 6, 6]:
        (i,) = (j for j in range(4) if word[j] == word[(j + 1) % 4] == 3)
        terms = (((i + 1) % 4, (i + 3) % 4), (i, (i + 2) % 4, (i + 1) % 4))
    else:
        raise ValueError(word)
    return tuple(
        tuple((1 if i == term[0] else -1 if i in term else 0, 0) for i in range(n))
        for term in terms
    )


def _primitive(row):
    g = gcd(*row)
    return [x // g for x in row] if g > 1 else row


def _phase_one(columns):
    """Return (True, x>0 with Cx=0) or (False, y with yC>=0 nonzero)."""
    n = len(columns)
    if not n:
        return True, []
    m = len(columns[0])
    # Shift x by ones and add artificial variables as initial basis.
    # Last two columns are the objective scale and the right-hand side.
    table, signs = [], []
    basis = list(range(n, n + m))
    for i, row in enumerate(zip(*columns)):
        rhs = -sum(row)
        s = 1 if rhs >= 0 else -1
        signs.append(s)
        table.append([s * x for x in row] + [0] * m + [0, abs(rhs)])
        table[-1][n + i] = 1
    goal = [sum(col) for col in zip(*table)] if m else [0] * (n + 2)
    goal[-2] = 1
    for j in range(n, n + m):
        goal[j] -= 1

    while goal[-1]:
        # Bland pivoting. Each row has an arbitrary positive scale.
        j = next((k for k in range(n + m) if goal[k] > 0), None)
        if j is None:
            y = [-s * (goal[n + i] + goal[-2]) for i, s in enumerate(signs)]
            return False, _primitive(y)
        p = None
        for i, row in enumerate(table):
            if row[j] <= 0:
                continue
            if p is None or (row[-1] * table[p][j], basis[i]) < (
                table[p][-1] * row[j],
                basis[p],
            ):
                p = i
        if p is None:
            raise ArithmeticError("unbounded phase I")
        pivot = table[p]

        def eliminate(row):
            a, b = pivot[j], row[j]
            return _primitive([a * x - b * y for x, y in zip(row, pivot)])

        for i, row in enumerate(table):
            if i != p and row[j]:
                table[i] = eliminate(row)
        goal = eliminate(goal)
        basis[p] = j
    scale = lcm(*(row[j] for j, row in zip(basis, table) if j < n))
    x = [scale] * n
    for j, row in zip(basis, table):
        if j < n:
            x[j] += (scale // row[j]) * row[-1]
    return True, _primitive(x)


def _verified(columns, yes, witness):
    if yes:
        return (
            len(columns) == len(witness)
            and all(k > 0 for k in witness)
            and all(sum(k * b for k, b in zip(witness, row)) == 0 for row in zip(*columns))
        )
    if not columns or len(witness) != len(columns[0]):
        return False
    row = [sum(x * y for x, y in zip(witness, col)) for col in columns]
    return min(row) >= 0 and max(row) > 0


@lru_cache(maxsize=32768)
def _positive(columns):
    if not columns:
        return True
    yes, witness = _phase_one(columns)
    if not _verified(columns, yes, witness):
        raise ArithmeticError("invalid primal or dual witness")
    return yes


def _projected_darts(faces):
    """Weight of one extra unit on one face side, projected off M."""
    index = {}
    darts = {}
    for i, (v, w) in enumerate(faces):
        a, b = _coefficients(tuple(w))
        for j, x in enumerate(v):
            y = v[(j + 1) % len(v)]
            if (x, y) in darts:
                raise ValueError("inconsistent orientations")
            k = index.setdefault((min(x, y), max(x, y)), len(index))
            # (p+q*t)(u+v*t)=(p*u+q*v)+(q*u+(p-q)*v)*t.
            (p, q), (r, s) = a[j], b[j]
            darts[x, y] = (k, 4 * i, (p, q, r, s), (q, p - q, s, r - s))
    if len(darts) != 2 * len(index):
        raise ValueError("parent must be closed")
    trans = fmpz_mat(2 * len(index), 4 * len(faces))
    for k, start, u, v in darts.values():
        for h, pair in enumerate((u, v)):
            for j, b in enumerate(pair):
                trans[2 * k + h, start + j] += b
    kernel, dim = trans.nullspace()
    # Left kernel basis up to harmless scaling.
    proj = [
        tuple(_primitive([int(kernel[i, j]) for i in range(trans.ncols())]))
        for j in range(dim)
    ]

    def image(start, col):
        return tuple(sum(row[start + i] * x for i, x in enumerate(col)) for row in proj)

    return {d: image(start, u) + image(start, v) for d, (_, start, u, v) in darts.items()}


class OpeningLengths:
    """All markings refer to the given oriented parent faces.

    A truncation is (triangle index, cut vertex). A strip is (i,j,kind),
    where kind is 'Z' or 'R'. For a Z, i->j occurs on the surviving
    parent face beside the long base. Either orientation works for an R.
    """

    def __init__(self, parent_faces):
        faces = list(parent_faces)
        self.side = _projected_darts(faces)
        self.dim = len(next(iter(self.side.values()))) // 2
        self.cut = {}
        for i, (v, w) in enumerate(faces):
            if len(v) == 3:
                for j, x in enumerate(v):
                    opposite = self.side[v[(j + 1) % 3], v[j - 1]]
                    self.cut[i, x] = tuple(-a for a in opposite)

    def _matrix(self, truncations, strips):
        truncations, strips = tuple(truncations), tuple(strips)
        # Components of equal new lengths.
        roots = {x: x for _, x in truncations}
        for i, j, kind in strips:
            if kind not in ("Z", "R"):
                raise ValueError(kind)
            a, b = roots.setdefault(i, i), roots.setdefault(j, j)
            if a != b:
                for v in roots:
                    if roots[v] == b:
                        roots[v] = a
        d = self.dim
        sums = {r: [0] * (2 * d) for r in set(roots.values())}
        for c in truncations:
            row = sums[roots[c[1]]]
            for k, z in enumerate(self.cut[c]):
                row[k] += z
        for i, j, kind in strips:
            if kind == "Z":
                row = sums[roots[i]]
                for k, z in enumerate(self.side[i, j]):
                    row[k] += z
        columns = tuple(
            c for r in sorted(sums) for c in (tuple(sums[r][:d]), tuple(sums[r][d:]))
        )
        return columns, roots

    def test(self, truncations, strips):
        """Check exact positivity of new increments."""
        cols, _ = self._matrix(truncations, strips)
        # Zero columns are free. Repeated columns can share a positive sum.
        return _positive(tuple(sorted({c for c in cols if any(c)})))

    def certificate(self, truncations, strips):
        """JSON-compatible primal/dual certificate for the projected equations."""
        cols, roots = self._matrix(truncations, strips)
        yes, witness = _phase_one(cols)
        if not _verified(cols, yes, witness):
            raise ArithmeticError("invalid witness")
        components = [
            sorted(x for x in roots if roots[x] == r) for r in sorted(set(roots.values()))
        ]
        return dict(
            feasible=yes,
            components=components,
            columns=cols,
            positive_pairs=witness if yes else None,
            separating_row=None if yes else witness,
        )


@lru_cache(maxsize=8)
def _checker(faces):
    return OpeningLengths(faces)


def _parse(faces, zero_edges):
    """Undo an opening with a matching of zero edges."""
    faces = [(tuple(v), tuple(w)) for v, w in faces]
    roots = {y: x for x, y in zero_edges}
    if (
        len(roots) != len(zero_edges)
        or set(roots) & set(roots.values())
        or len(set(roots.values())) != len(roots)
    ):
        raise ValueError("zero edges must be a matching")
    parent, cuts, strips = [], [], []
    for v, w in faces:
        p = tuple(roots.get(t, t) for t in v)
        if len(v) == len(set(p)):
            parent.append((p, w))
            continue
        q = tuple(dict.fromkeys(p))
        if len(v) != 4:
            raise ValueError("only Z and R can contract")
        if len(q) == 3 and sorted(w) == [3, 3, 6, 6]:
            (i,) = (a for a in range(4) if p[a] == p[a - 1])
            if w[i] != 6 or w[i - 1] != 6:
                raise ValueError("triangle corner must contract at short base")
            cuts.append((len(parent), p[i]))
            parent.append((q, (3, 3, 3)))
        elif len(q) == 2 and sorted(w) == [3, 3, 6, 6]:
            (i,) = (a for a in range(4) if w[a] == w[a - 1] == 3)
            if p[i] == p[i - 1]:
                raise ValueError("long base cannot contract")
            strips.append((p[i], p[i - 1], "Z"))
        elif len(q) == 2 and w == (4,) * 4:
            strips.append((*q, "R"))
        else:
            raise ValueError("unrecognized contraction")
    return _checker(tuple(parent)), cuts, strips


def feasible(faces, zero_edges):
    """Length decision for a valid opening, with sorted zero edge pairs."""
    checker, cuts, strips = _parse(faces, zero_edges)
    return checker.test(cuts, strips)


def certificate(faces, zero_edges):
    checker, cuts, strips = _parse(faces, zero_edges)
    return checker.certificate(cuts, strips)
