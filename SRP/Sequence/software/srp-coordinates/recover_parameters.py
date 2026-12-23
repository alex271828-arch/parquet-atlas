"""Recognize small individual algebraic numbers inside an isolated Forge system.

Newton iteration and FLINT recognition only propose values. Exact substitution
and membership of the whole tuple in the producer's isolating box establish
that these are the parameters of this particular realization.
"""

import ctypes
import sys
from fractions import Fraction
from functools import lru_cache

import mpmath
import sympy as sp
from exact_runtime import A


@lru_cache(maxsize=1)
def _flint_api():
    lib = sys.modules[A.__module__]
    ptr, slong = lib.ptr, ctypes.c_long
    return (
        lib,
        lib.bind("_acb_vec_init", [slong], ptr),
        lib.bind("_acb_vec_clear", [ptr, slong]),
        lib.bind("acb_set_arb", [ptr, ptr]),
        lib.bind("arb_set_str", [ptr, ctypes.c_char_p, slong], ctypes.c_int),
        lib.bind(
            "qqbar_guess", [ptr, ptr, slong, slong, ctypes.c_int, slong], ctypes.c_int
        ),
        lib.bind("qqbar_is_real", [ptr], ctypes.c_int),
    )


def _propose(mp, x, degree, bits):
    lib, alloc, clear, assign, read, guess, real = _flint_api()
    ball, z = lib.ball_alloc(1), alloc(1)
    try:
        digits = mp.dps - 15
        # A wide ball is deliberate. Guesses are always verified independently.
        text = f"[{mp.nstr(x, digits)} +/- 1e-{digits - 2}]".encode("ascii")
        if read(ball, text, mp.prec):
            raise ArithmeticError("Failed to convert Newton iterate to an Arb ball")
        assign(z, ball)
        value = A()
        if guess(value.p, z, degree, bits, 0, mp.prec) and real(value.p):
            return value
    finally:
        clear(z, 1)
        lib.ball_clear(ball, 1)


@lru_cache(maxsize=64)
def _polynomials(names, equations):
    symbols = sp.symbols(names)
    variables = dict(zip(names, symbols))
    # All inputs come from the producer's bound witness and are polynomials
    # over Q. Clear denominators before numerical evaluation at any precision.
    polys = [
        sp.Poly(e, *symbols, domain=sp.QQ).clear_denoms()[1].as_expr()
        for e in (sp.sympify(s, locals=variables) for s in equations)
    ]
    jacobian = sp.Matrix(polys).jacobian(symbols)
    return (
        sp.lambdify(symbols, polys, modules="math", cse=True),
        sp.lambdify(symbols, jacobian.tolist(), modules="math", cse=True),
    )


@lru_cache(maxsize=64)
def _recognize(names, equations, centers, radius):
    from enclosed_sources import _evaluate

    function, jacobian = _polynomials(names, equations)
    mp = mpmath.mp.clone()
    rational_centers = tuple(map(Fraction, centers))
    radius = Fraction(radius)
    # Cheap low-degree recognition first. A higher bound is useful only when
    # the extra precision can distinguish the more numerous possible roots.
    for digits, degree, bits in (
        (80, 8, 24),
        (210, 16, 48),
        (420, 24, 64),
        (740, 20, 128),
        (2600, 20, 160),
    ):
        mp.dps = digits
        x = mp.matrix([mp.mpf(v.numerator) / v.denominator for v in rational_centers])
        tolerance = mp.power(10, 5 - digits)
        try:
            for _ in range(12):
                delta = mp.lu_solve(mp.matrix(jacobian(*x)), mp.matrix(function(*x)))
                x -= delta
                if mp.norm(delta, "inf") < tolerance:
                    break
            else:
                continue
        except ZeroDivisionError:
            continue
        values = {}
        for name, approximation, center in zip(names, x, rational_centers):
            candidate = _propose(mp, approximation, degree, bits)
            # A coordinate in a quadratic extension may have twice the degree
            # of its square. Its sign is only a proposal until the exact
            # equations and the rational isolation box select the whole tuple.
            if candidate is None and digits == 2600:
                sq = _propose(mp, approximation * approximation, degree, bits)
                if sq is not None and sq.sign() >= 0:
                    candidate = sq.sqrt()
                    if approximation < 0:
                        candidate = -candidate
            if (
                candidate is None
                or (candidate - (center - radius)).sign() < 0
                or ((center + radius) - candidate).sign() < 0
            ):
                break
            values[name] = candidate
        else:
            if all(_evaluate(e, values) == 0 for e in equations):
                return values
    return None


def recognize_parameters(model):
    return _recognize(
        tuple(model["parameters"]),
        tuple(model["equations"]),
        tuple(model["center"]),
        model["radius"],
    )
