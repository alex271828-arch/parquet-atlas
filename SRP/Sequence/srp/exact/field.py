"""Fast exact operations in a field already present among the coordinates.

Use rational polynomials in one of the original normalized scalars. Every
change of representation is checked by exact evaluation. When no such field
is found, the regular qqbar checks are still available.
"""

import ctypes as C

from flint import __FLINT_VERSION__, fmpq, fmpq_poly

from .algebraic import A, bind, free, ptr

if __FLINT_VERSION__ != "3.6.0":
    raise ImportError("The fmpq_poly binding requires FLINT 3.6.0")

_init = bind("fmpq_poly_init", [ptr])
_clear = bind("fmpq_poly_clear", [ptr])
_get = bind("fmpq_poly_get_str", [ptr], ptr)
_set = bind("fmpq_poly_set_str", [ptr, C.c_char_p], C.c_int)
_express = bind("qqbar_express_in_field", [ptr, ptr, ptr, C.c_long, C.c_int, C.c_long], C.c_int)
_eval = bind("qqbar_evaluate_fmpq_poly", [ptr, ptr, ptr])


class _Polynomial(C.Structure):
    # FLINT 3.6 fmpq_poly_struct. FLINT owns and clears all coefficients.
    _fields_ = [("coeffs", ptr), ("alloc", C.c_long), ("length", C.c_long), ("den", C.c_long)]


def evaluate(g, f):
    if not f:
        return A(0)
    rep = (str(len(f)) + "  " + " ".join(map(str, f))).encode("ascii")
    poly = _Polynomial()
    out = C.byref(poly)
    _init(out)
    try:
        if _set(out, rep):
            raise ArithmeticError("invalid field polynomial")
        value = A()
        _eval(value.p, out, g.p)
        return value
    finally:
        _clear(out)


def express(g, value, *, bits=168, precision=None):
    """Find and verify f over Q with f(g) = value. Failure gives no exclusion."""
    if precision is None:
        precision = 180 * g.degree() + 128
    if not value:
        return fmpq_poly()
    if value == g:
        return fmpq_poly([0, 1])
    raw = _Polynomial()
    out = C.byref(raw)
    _init(out)
    try:
        if not _express(out, g.p, value.p, bits, 0, precision):
            return None
        buffer = _get(out)
        try:
            length, *entries = C.string_at(buffer).decode("ascii").split()
        finally:
            free(buffer)
    finally:
        _clear(out)
    f = fmpq_poly([fmpq(e) for e in entries])
    if len(f) != int(length) or evaluate(g, f) != value:
        raise ArithmeticError("unverified field expression")
    return f


class Field:
    def __init__(self, g, rows, weights):
        self.generator = g
        self.rows = rows
        self.weights = weights
        self.values = {}

    def value(self, f):
        key = tuple(f)
        if key not in self.values:
            self.values[key] = evaluate(self.generator, f)
        return self.values[key]

    def distance(self, i, j):
        return self.value(
            sum(
                w * (a - b) * (a - b) for w, a, b in zip(self.weights, self.rows[i], self.rows[j])
            )
        )

    def orient(self, a, b, c, d):
        def vec(i):
            return [x - y for x, y in zip(self.rows[i], self.rows[a])]

        u, v, w = vec(b), vec(c), vec(d)
        return self.value(
            sum(
                u[i] * (v[(i + 1) % 3] * w[(i + 2) % 3] - w[(i + 1) % 3] * v[(i + 2) % 3])
                for i in range(3)
            )
        ).sign()


def coordinates(points, base_size):
    if max(v.degree() for row in points for v in row) < 12:
        return None
    weights = (1, 3, 6) if base_size == 3 else (1, 1, 1)
    scales = [A(w).sqrt() for w in weights]
    normalized = [[v / s if s != 1 else v for v, s in zip(row, scales)] for row in points]
    values = [v for row in normalized for v in row]
    degree = max(v.degree() for v in values)
    if degree > 20 or any(degree % v.degree() for v in values):
        return None
    g = min((v for v in values if v.degree() == degree), key=lambda x: len(x.text()))
    rows = []
    for row in normalized:
        out = [express(g, x) for x in row]
        if any(q is None for q in out):
            return None
        rows.append(out)
    return Field(g, rows, weights)
