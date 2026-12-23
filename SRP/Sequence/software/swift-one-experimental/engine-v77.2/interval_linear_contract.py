"""Sequential outward contraction for an interval linear necessary system.

Given interval A, b and delta, retain every x in delta for which some real
matrix M in A and real right-hand side y in b satisfy M*x=y. This includes the
mean-value system A=C*J(X), b=-C*F(mid), delta=X-mid used by interval Newton.

Only division by an interval proved to exclude zero is performed. Singular or
nonfinite rows make no update. A rounded intersection may be retained only if
it is contained in the old ball, so the routine never widens an enclosure.
No uniqueness or existence claim follows from contraction alone.
"""
from flint import arb


def _matrix_rows(matrix):
    if hasattr(matrix, 'nrows') and hasattr(matrix, 'ncols'):
        return [[arb(matrix[i, j]) for j in range(matrix.ncols())]
                for i in range(matrix.nrows())]
    return [[arb(x) for x in row] for row in matrix]


def _vector(values):
    if hasattr(values, 'nrows') and hasattr(values, 'ncols'):
        if values.ncols() == 1:
            return [arb(values[i, 0]) for i in range(values.nrows())]
        if values.nrows() == 1:
            return [arb(values[0, i]) for i in range(values.ncols())]
        raise ValueError('Expected a row or column vector')
    return [arb(x) for x in values]


def contract(matrix, rhs, delta, *, sweeps=2):
    """Return excluded/contracted/unchanged and the retained displacement box.

Inputs may be Arb matrices or nested/scalar sequences. Coordinate order is
preserved. Each successful update is used immediately in subsequent rows.
An inconclusive diagonal does not trigger row swapping or a branch choice.
"""
    if type(sweeps) is not int or sweeps < 0:
        raise ValueError('Nonnegative integer sweep count required')
    rows, b, x = _matrix_rows(matrix), _vector(rhs), _vector(delta)
    n = len(x)
    if len(rows) != n or len(b) != n or any(len(row) != n for row in rows):
        raise ValueError('Expected an n by n matrix and two length-n vectors')
    updates = 0
    uncertain_pivots = set()
    nonfinite_rows = set()
    performed = 0
    if any(not value.is_finite() for value in x):
        return dict(status='unchanged', excluded=False, delta=x, updates=0,
                    sweeps=0, uncertain_pivots=[], nonfinite_rows=[],
                    reason='nonfinite incoming displacement retained')
    for sweep in range(sweeps):
        performed += 1
        before = updates
        for i, row in enumerate(rows):
            pivot = row[i]
            if not pivot.is_finite() or not b[i].is_finite() or any(not a.is_finite() for a in row):
                nonfinite_rows.add(i)
                continue
            if pivot.contains(0):
                uncertain_pivots.add(i)
                continue
            residual = b[i]-sum((row[j]*x[j] for j in range(n) if j != i), arb(0))
            restriction = residual/pivot
            if not restriction.is_finite():
                nonfinite_rows.add(i)
                continue
            try:
                intersection = x[i].intersection(restriction)
            except ValueError:
                return dict(status='excluded', excluded=True, delta=x, updates=updates,
                            sweeps=performed, uncertain_pivots=sorted(uncertain_pivots),
                            nonfinite_rows=sorted(nonfinite_rows), row=i,
                            reason='necessary linear row is disjoint from retained coordinate')
            # An Arb intersection is itself a rounded enclosing ball. Keep
            # the prior ball on outward-rounding ties, rather than widen it.
            if x[i].contains(intersection) and not intersection.contains(x[i]):
                x[i] = intersection
                updates += 1
        if updates == before:
            break
    return dict(status='contracted' if updates else 'unchanged', excluded=False,
                delta=x, updates=updates, sweeps=performed,
                uncertain_pivots=sorted(uncertain_pivots),
                nonfinite_rows=sorted(nonfinite_rows),
                reason='necessary linear enclosure contracted' if updates else 'no proved contraction')


# Descriptive alias for callers that already use another contract function.
gauss_seidel_contract = contract
