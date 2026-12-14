"""Exact positive side lengths for faces with fixed cyclic angle words.

Each face is a sequence of (undirected edge name, angle label at its start).
Equal names share one unknown, including when two faces traverse it oppositely.
Each face uses its own coordinate plane. The constraints here are intrinsic;
convex dihedrals, global embedding, and parquet dissections have separate tests.

To screen all assignments emitted by the trivalent panel screen:
  python3.10 parquet_trivalent_panel_screen.py | python3.10 parquet_side_lengths.py
"""

from fractions import Fraction
from itertools import chain

from parquet_mixed_chains import REAL, trig


def trivalent_patch(seed, panels):
    """Name the edges of a seed and its cyclically ordered edge neighbours."""
    n = len(seed)
    if len(panels) != n:
        raise ValueError("Expected one panel per seed edge.")
    base = [f"base_{i}" for i in range(n)]
    spoke = [f"spoke_{i}" for i in range(n)]
    faces = [list(zip(base, seed))]
    for i, word in enumerate(panels):
        rim = [f"rim_{i}_{j}" for j in range(len(word)-3)]
        edges = [base[i], spoke[(i+1) % n], *rim, spoke[i]]
        if len(edges) != len(word):
            raise ValueError("A panel needs at least three sides.")
        faces.append(list(zip(edges, word)))
    return faces


def closure_matrix(faces):
    """Return the names and two exact linear closure equations for each face."""
    faces = [list(face) for face in faces]
    names = list(dict.fromkeys(edge for edge, _ in chain.from_iterable(faces)))
    columns = {name: j for j, name in enumerate(names)}
    zero, one = REAL(0), REAL(1)
    rows = []
    for face in faces:
        if (len(face) < 3 or any(not isinstance(n, int) or n < 3 for _, n in face)
                or sum(Fraction(1, n) for _, n in face) != 1):
            raise ValueError("A convex face must have exterior turns summing to 2*pi.")
        x, y = [zero]*len(names), [zero]*len(names)
        u, v = one, zero
        for i, (edge, _) in enumerate(face):
            j = columns[edge]
            x[j], y[j] = x[j]+u, y[j]+v
            interior_cos, sine = trig(face[(i+1) % len(face)][1], True)
            cosine = -interior_cos
            u, v = cosine*u-sine*v, sine*u+cosine*v
        assert (u, v) == (one, zero)
        rows.extend((x, y))
    return names, rows


def positive_lengths(rows):
    """Return (positive lengths, None) or (None, separating row multipliers).

    For the homogeneous system A*l=0, positivity is equivalent by scaling
    to l=1+y with y>=0. Phase I simplex on A*y=-A*1 starts with one
    artificial variable per row. Bland's entering and leaving rules avoid
    cycling at degenerate bases. Every comparison uses real algebraic numbers.
    """
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("Expected a nonempty rectangular closure matrix.")
    m, n = len(rows), len(rows[0])
    zero, one = REAL(0), REAL(1)
    signs, tableau, rhs = [], [], []
    for i, row in enumerate(rows):
        total = sum(row, zero)
        sign = -1 if REAL.gt(total, 0) else 1
        signs.append(sign)
        rhs.append(-sign*total)
        tableau.append([sign*a for a in row] + [one if i == j else zero for j in range(m)])
    basis = list(range(n, n+m))

    while True:
        # Maximize minus the sum of the artificial variables.
        artificial = [i for i, j in enumerate(basis) if j >= n]
        if not any(rhs[i] != 0 for i in artificial):
            lengths = [one]*n
            for i, j in enumerate(basis):
                if j < n:
                    lengths[j] = one+rhs[i]
            assert all(REAL.gt(a, 0) for a in lengths)
            assert all(sum((a*x for a, x in zip(row, lengths)), zero) == 0 for row in rows)
            return lengths, None
        entering = None
        for j in range(n+m):
            if j in basis:
                continue
            gain = sum((tableau[i][j] for i in artificial), zero) - int(j >= n)
            if REAL.gt(gain, 0):
                entering = j
                break
        if entering is None:
            # A^T*dual >= 0 and at least one entry is positive. Taking its
            # inner product with any strictly positive l rules out A*l=0.
            dual = [-signs[k]*sum((tableau[i][n+k] for i in artificial), zero)
                    for k in range(m)]
            projected = [sum((d*a for d, a in zip(dual, column)), zero) for column in zip(*rows)]
            assert all(not REAL.lt(v, 0) for v in projected) and any(REAL.gt(v, 0) for v in projected)
            return None, dual
        leaving, best = None, None
        for i, row in enumerate(tableau):
            if REAL.gt(row[entering], 0):
                ratio = rhs[i]/row[entering]
                if leaving is None or REAL.lt(ratio, best) or (ratio == best and basis[i] < basis[leaving]):
                    leaving, best = i, ratio
        assert leaving is not None  # The objective has the upper bound zero.
        pivot = tableau[leaving][entering]
        pivot_row = [a/pivot for a in tableau[leaving]]
        tableau[leaving] = pivot_row
        rhs[leaving] = best
        for i, row in enumerate(tableau):
            factor = row[entering]
            if i != leaving and factor != 0:
                tableau[i] = [a-factor*b for a, b in zip(row, pivot_row)]
                rhs[i] -= factor*best
        basis[leaving] = entering


def screen_lengths(seed, panels):
    """Check a single face-word assignment from the trivalent panel screen."""
    names, rows = closure_matrix(trivalent_patch(seed, panels))
    lengths, dual = positive_lengths(rows)
    result = {'panels': panels, 'edge_variables': len(names), 'closure_equations': len(rows),
              'positive_lengths_exist': lengths is not None}
    if lengths is not None:
        result['one_exact_solution'] = dict(zip(names, map(repr, lengths)))
    else:
        # Multipliers are for the seed's x,y rows, then each panel's x,y rows.
        result['separating_row_multipliers'] = list(map(repr, dual))
    return result


if __name__ == '__main__':
    import json
    import sys

    result = []
    for belt in json.load(sys.stdin):
        solutions = [screen_lengths(belt['face'], panels) for panels in belt['surviving_assignments']]
        result.append({'face': belt['face'], 'belt': belt['belt'], 'length_tests': solutions})
    print(json.dumps(result, indent=2))
