"""Exact shared positive side-length test for the residual small faces of pass B."""
from math import isqrt

import z3


def closure_rows(t):
    representatives = [d for d, e in enumerate(t.twin) if d < e]
    number = {d: i for i, d in enumerate(representatives)}
    # Each scalar is a + b*s with s = 2 cos(2 pi/5), s^2 = 1-s.
    fifth = (((1, 0), (0, 0)), ((0, 0), (1, 0)), ((-1, 0), (0, 1)),
             ((0, -1), (0, -1)), ((0, 1), (-1, 0)))
    # A decagon has twice the five pentagon directions: in each odd
    # position use the negative of the opposite even direction.
    tenth = tuple(fifth[j//2] if j % 2 == 0 else
                  tuple((-a, -b) for a, b in fifth[((j+5) % 10)//2])
                  for j in range(10))
    triangular = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    square = ((1, 0), (0, 1), (-1, 0), (0, -1))
    rows = []
    for face in t.faces:
        labels = {t.label[d] for d in face}
        if labels in ({5}, {10}):
            directions = fifth if labels == {5} else tenth
        else:
            assert labels == {4} or labels <= {3, 6}
            basis = square if labels == {4} else triangular
            directions = tuple(((x, 0), (y, 0)) for x, y in basis)
        coordinate_rows = [[], []]
        j = 0
        for d in face:
            edge = number[min(d, t.twin[d])]
            for row, (a, b) in zip(coordinate_rows, directions[j]):
                if a or b:
                    row.append((edge, a, b))
            j = (j + len(directions)//t.label[t.follow[d]]) % len(directions)
        assert j == 0
        rows.extend(coordinate_rows)
    return rows, len(representatives)


def solve(conditions):
    solver = z3.SolverFor("QF_LRA")
    solver.add(conditions)
    status = solver.check()
    if status == z3.unknown:
        raise RuntimeError(solver.reason_unknown())
    return status == z3.sat


def field_certificate(rows, size, bounds, dual):
    # Search over Q(s) for positive lengths, or for a Gordan alternative:
    # a linear combination of the closure rows that is nonnegative on each
    # edge and strictly positive on at least one. Check signs at both ends
    # of a rational interval containing s to certify signs at s itself.
    if dual:
        columns = [[] for _ in range(size)]
        for row_id, row in enumerate(rows):
            for edge, a, b in row:
                columns[edge].append((row_id, a, b))
        size, rows = len(rows), columns
    p = [z3.Real(f"p{i}") for i in range(size)]
    q = [z3.Real(f"q{i}") for i in range(size)]
    raw, radical = [], []
    for row in rows:
        raw.append(z3.Sum([a*p[i] + b*q[i] for i, a, b in row]))
        radical.append(z3.Sum([a*q[i] + b*(p[i]-q[i]) for i, a, b in row]))
    lo, hi, den = bounds
    if dual:
        values = [[den*x + bound*y for x, y in zip(raw, radical)] for bound in (lo, hi)]
        return solve([value >= 0 for side in values for value in side]
                     + [z3.Sum(side) >= 1 for side in values])
    return solve([x == 0 for x in raw + radical]
                 + [den*x + bound*y >= 1 for x, y in zip(p, q) for bound in (lo, hi)])


def positive_lengths(t):
    rows, n = closure_rows(t)
    edges = [z3.Real(f"e{i}") for i in range(n)]
    rational = [z3.Sum([a*edges[i] for i, a, b in row]) == 0
                for row in rows if all(b == 0 for _, _, b in row)]
    if not solve([x >= 1 for x in edges] + rational):
        return False
    if 5 not in t.label and 10 not in t.label:
        return True
    # Both alternatives have witnesses over the ordered coefficient field.
    # Eventually a sufficiently small interval certifies every nonzero sign.
    den = 1000
    while True:
        lo = (isqrt(5*den**2) - den)//2
        bounds = lo, lo + 1, den
        if field_certificate(rows, n, bounds, dual=False):
            return True
        if field_certificate(rows, n, bounds, dual=True):
            return False
        den *= 1000
