"""Exact face closure for the triangular, rectangular and pentagonal grids, with optional cuts.

A triangular corner cut by a length z restores z to both incident
sides of the original face. Each permanent edge and each correction
is a variable shared by all the faces using it.

Resolve coefficients over Q(t), t^2 = 1-t and t > 0. Requiring both
rational coordinates of a positive length to be positive is exact on
each choice of support. Approximate in a kernel basis over Q(t), then
multiply all lengths by a sufficiently large power of 1+t. The positive
embedding grows, and the conjugate tends to zero.
"""

from math import gcd, lcm
from contextlib import contextmanager
from array import array
from ctypes import CDLL, c_int, c_void_p
from itertools import chain
from pathlib import Path
from multiprocessing import get_context
from tempfile import TemporaryDirectory
import os
import shlex
import subprocess

from flint import fmpz_mat


def coefficients(word):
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
        tuple((1 if i == term[0] else -1 if i in term else 0, 0) for i in range(n)) for term in terms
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


_native = None


def _load(library):
    global _native
    _native = CDLL(str(library)).phase_one
    _native.argtypes = (c_int, c_int, c_void_p, c_void_p)
    _native.restype = c_int


@contextmanager
def pool(workers):
    """Share a compiled phase-I witness generator among the pass B workers."""
    with TemporaryDirectory() as folder:
        lib = Path(folder).resolve() / "phase.so"
        cxx = shlex.split(os.getenv("CXX", "c++"))
        source = Path(__file__).resolve().with_suffix(".cpp")
        subprocess.run(
            [*cxx, "-std=c++20", "-O3", "-fPIC", "-shared", source, "-o", lib],
            check=True,
        )
        with get_context("spawn").Pool(workers, initializer=_load, initargs=(lib,)) as workers_pool:
            yield workers_pool


def _proposal(columns):
    """Use arbitrary precision on overflow or unsupported dimensions."""
    if _native is None or not columns:
        return _phase_one(columns)
    n, m = len(columns), len(columns[0])
    if max(m, n) > 512 or not m or any(len(c) != m for c in columns):
        return _phase_one(columns)
    try:
        data = array("q", chain.from_iterable(columns))
    except OverflowError:
        return _phase_one(columns)
    if data.itemsize != 8:
        return _phase_one(columns)
    out = array("q", [0]) * max(m, n)
    result = _native(n, m, data.buffer_info()[0], out.buffer_info()[0])
    if result not in (0, 1):
        return _phase_one(columns)
    return bool(result), out[: n if result else m].tolist()


def solve(columns):
    """Check each primal solution or separating covector by direct evaluation."""
    ok, witness = _proposal(columns)
    if not _verified(columns, ok, witness):
        raise ArithmeticError("Invalid phase I certificate")
    return ok, witness


def equations(t, edge, cut, pentagons, n, *, omit_large=False):
    """Close the small faces in the original map, adding a cut length
    to each side incident to the affected corner. Close the five possible
    wheel sides as a pentagon. In pass B we may omit larger faces here
    and handle their closure separately.
    """
    rows = []
    pentagon = coefficients((5,) * 5)
    for f in t.faces:
        word = tuple(t.label[d] for d in f)
        if word[0] > 6:
            if omit_large:
                continue
            raise ValueError("Large face requires a separate closure test")
        if word[0] in (4, 5):
            terms = coefficients(word)
        else:
            x, y = 1, 0
            directions = []
            for d in f:
                directions.append(((x, 0), (y, 0)))
                for _ in range(6 // t.label[t.follow[d]]):
                    x, y = -y, x + y
            assert (x, y) == (1, 0)
            terms = zip(*directions)
        for terms_row in terms:
            row = []
            for d, (a, b) in zip(f, terms_row):
                row.append((edge[min(d, t.twin[d])], a, b))
                for end in (d, t.follow[d]):
                    if end in cut:
                        row.append((cut[end], a, b))
            rows.append(row)
    for p in pentagons:
        for terms_row in pentagon:
            rows.append([(j, a, b) for j, (a, b) in zip(p, terms_row)])

    # Use both columns, for multiplication by 1 and by t, with t^2 = 1 - t.
    dim = 2 if t.pentagons or pentagons else 1
    cols = [[[0] * (dim * len(rows)) for _ in range(dim)] for _ in range(n)]
    for i, row in enumerate(rows):
        for j, a, b in row:
            cols[j][0][dim * i] += a
            if dim == 2:
                cols[j][0][2 * i + 1] += b
                cols[j][1][2 * i] += b
                cols[j][1][2 * i + 1] += a - b
    return cols


def feasible(cols, required, forbidden):
    """Search the maximal nonnegative support by exact primal/dual steps."""
    active = set(range(len(cols))) - forbidden
    while required <= active:
        ids = [(i, c) for i in sorted(active) for c in cols[i]]
        live, proof = solve([c for i, c in ids])
        if live:
            return True
        killed = {i for i, c in ids if sum(a * b for a, b in zip(c, proof)) > 0}
        if not killed:
            raise ArithmeticError("no certified zero")
        active -= killed
    return False


def balance(cols, slots):
    """Strict balance of all permanent columns and exactly the selected cuts."""
    perm = [col for group in cols[: len(cols) - len(slots)] for col in group]

    def good(C):
        if not C:
            return True
        ok, _ = solve(C)
        return ok

    # A positively balanced block permits arbitrary signed increments in
    # its span. Project that span away, just as in pass B.
    block = perm
    rest = []
    while block and slots:
        ok, y = solve(block)
        if ok:
            break
        keep = []
        for c in block:
            (rest if sum(a * b for a, b in zip(c, y)) else keep).append(c)
        assert len(keep) < len(block)
        block = keep
    if block and slots:
        M = fmpz_mat(block)
        K, n = M.nullspace()
        assert M.rank() + n == M.ncols() and K.rank() == n and (M * K).is_zero()

        def project(group):
            if not group:
                return []
            return [[int(row[j]) for j in range(n)] for row in (fmpz_mat(group) * K).tolist()]

        cols = {i: project(cols[i]) for i in slots.values()}
        perm = project(rest)
    return lambda S: good(perm + [col for v in S for col in cols[slots[v]]])
