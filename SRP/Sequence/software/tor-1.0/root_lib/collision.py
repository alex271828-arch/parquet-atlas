"""Singular terminal check for triangle maps with a rational collapsed pose.

Adapted from the local Taylor certificate in triangle_walk_fold.py. The
reference is only a proposal, generated from this box. Verification takes
place in rational and Arb arithmetic. No global search or catalogue is used.
"""

from fractions import Fraction

from flint import arb, arb_mat, fmpq, fmpq_mat, fmpq_poly

from geo_lib.algebraic import A, det

# In coordinates x, y/sqrt(3), z/sqrt(6) squared length uses these weights.
WEIGHTS = (1, 3, 6)


def _pivots(matrix):
    reduced, rank = matrix.rref()
    return [next(j for j in range(matrix.ncols()) if reduced[i,j]) for i in range(rank)]


def _evaluate(coefficients, t):
    y = arb(0)
    for c in reversed(coefficients):
        y = y*t + arb(c)
    return y


def _system(model, p, with_jacobian):
    from roots import _triple, _gradient
    values, rows = [], []
    for u, v, _ in model.distances:
        r = [0] * model.n
        total = -1
        for j, weight in enumerate(WEIGHTS):
            d = p[u+j] - p[v+j]
            total += d*d*weight
            if with_jacobian:
                if u < model.n:
                    r[u+j] = 2*weight*d
                if v < model.n:
                    r[v+j] = -2*weight*d
        values.append(total)
        rows.append(r)
    for rule in model.rules:
        triple = _triple(p, rule)
        values.append(det(*triple))
        r = [0] * model.n
        if with_jacobian:
            for j, value in _gradient(rule, *triple):
                if j < model.n:
                    r[j] = value
        rows.append(r)
    return values, rows


def _rational(x):
    q = Fraction(float(x.mid())).limit_denominator(48)
    return fmpq(q.numerator, q.denominator)


def prove(model, bounds):
    """Prove every possible point of this box violates distinctness."""
    scales = [arb(w).sqrt() for w in WEIGHTS]
    box = [arb(float(a)).union(arb(float(b))) / scales[i%3]
           for i, (a, b) in enumerate(bounds)]
    p = [_rational(x) for x in box]
    # The fixed face is part of the gauge, so its transformation must be
    # exact. Do not silently round a different coordinate frame.
    for xyz in model.fixed.values():
        for x, w in zip(xyz, WEIGHTS):
            z = _rational(arb(float(x))/arb(w).sqrt())
            if A(Fraction(int(z.p), int(z.q))) * A(w).sqrt() != x:
                return False
            p.append(z)
            box.append(arb(z))
    if len({tuple(p[i:i+3]) for i in range(0, len(p), 3)}) == model.size:
        return False
    values, jac = _system(model, p, True)
    if any(values):
        return False
    J = fmpq_mat(jac)
    cols = _pivots(J)
    if len(cols) < model.n-1:
        return False
    rows = _pivots(J.transpose())
    hull = [b.union(arb(a)) for b, a in zip(box, p)]
    _, derivative = _system(model, hull, True)
    # If all coordinates are independent, or if the omitted one equals
    # its reference value, the mean derivative forces X=p.
    bound = arb_mat([[derivative[i][j] for j in cols] for i in rows]).inv()
    if not all(a.is_finite() for a in bound.entries()):
        return False
    if len(cols) == model.n:
        return True
    t = next(i for i in range(model.n) if i not in cols)
    span = box[t] - arb(p[t])
    inverse = fmpq_mat([[jac[i][j] for j in cols] for i in rows]).inv()
    y = [fmpq_poly([c]) for c in p]
    y[t] += fmpq_poly([0, 1])
    # Seek a polynomial arc y(T) with T = X_t-p_t and reduced residuals.
    # Failure of the formal arc alone is insufficient. At an incompatible
    # coefficient we also enclose the full remainder for each nonzero T.
    for k in range(1, 9):
        series, _ = _system(model, y, False)
        if any(q[j] for q in series for j in range(k)):
            return False
        correction = inverse * fmpq_mat([[-series[i][k]] for i in rows])
        if any(series[i][k] + sum(row[j]*correction[h,0] for h,j in enumerate(cols))
               for i, row in enumerate(jac)):
            # F(y(T))/T^k is polynomial, including at zero. If X is a
            # solution with T != 0 then Z=(X-y(T))/T^k, with Z_t=0,
            # must satisfy all rows of mean_J Z = -F(y(T))/T^k.
            rhs = [_evaluate(list(q)[k:], span) for q in series]
            region = [b.union(_evaluate(list(q), span)) for b,q in zip(box, y)]
            _, D = _system(model, region, True)
            minor = arb_mat([[D[i][j] for j in cols] for i in rows])
            z = minor.solve(arb_mat([[-rhs[i]] for i in rows])).entries()
            if any(not v.is_finite() for v in z):
                return False
            for value, row in zip(rhs, D):
                residual = value + sum(row[j]*v for j,v in zip(cols, z))
                if residual > 0 or residual < 0:
                    return True
            return False
        for h,j in enumerate(cols):
            y[j] += fmpq_poly([0]*k + [correction[h,0]])
    return False
