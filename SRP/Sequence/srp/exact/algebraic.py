"""Exact real algebraic scalars through FLINT's qqbar C API.

Each A owns one qqbar allocated by FLINT. All field operations, comparisons
and sign tests use that exact number. Convert to Arb for rigorous enclosures
or to a float for approximate display and search hints.
"""

import ctypes as C
import re
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import flint

# Use the same FLINT as python-flint on both macOS and Linux.
root_dir = Path(flint.__file__).resolve().parent
libs = list((root_dir / ".dylibs").glob("libflint.*.dylib"))
if not libs:
    libs = list((root_dir.parent / "python_flint.libs").glob("libflint*.so*"))
if len(libs) != 1:
    raise ImportError("Expected one bundled FLINT shared library")
lib = C.CDLL(str(libs[0]))
ptr, slong, ulong = C.c_void_p, C.c_long, C.c_ulong
if C.sizeof(slong) != 8 or C.sizeof(ptr) != 8:
    raise ImportError("The FLINT bindings require 64-bit longs and pointers")


def bind(name, args, result=None):
    """Bind a function without changing any other caller's ctypes signature."""
    function = lib[name]
    function.argtypes = args
    function.restype = result
    return function


# FLINT allocates and frees the vectors. No C structure layout is assumed here.
alloc = bind("_qqbar_vec_init", [slong], ptr)
clear = bind("_qqbar_vec_clear", [ptr, slong])
expr_alloc = bind("_fexpr_vec_init", [slong], ptr)
expr_clear = bind("_fexpr_vec_clear", [ptr, slong])
ball_alloc = bind("_arb_vec_init", [slong], ptr)
ball_clear = bind("_arb_vec_clear", [ptr, slong])
free = bind("flint_free", [ptr])

set_si = bind("qqbar_set_si", [ptr, slong])
set_value = bind("qqbar_set", [ptr, ptr])
_plus = bind("qqbar_add", [ptr, ptr, ptr])
_minus = bind("qqbar_sub", [ptr, ptr, ptr])
_times = bind("qqbar_mul", [ptr, ptr, ptr])
_divide = bind("qqbar_div", [ptr, ptr, ptr])
negative = bind("qqbar_neg", [ptr, ptr])
root = bind("qqbar_root_ui", [ptr, ptr, ulong])
sgn = bind("qqbar_sgn_re", [ptr], C.c_int)
equal = bind("qqbar_equal", [ptr, ptr], C.c_int)
cos_pi = bind("qqbar_cos_pi", [ptr, slong, ulong])
sin_pi = bind("qqbar_sin_pi", [ptr, slong, ulong])
degree_fn = bind("qqbar_degree", [ptr], slong)

expr_root = bind("qqbar_get_fexpr_root_indexed", [ptr, ptr])
expr_str = bind("fexpr_get_str", [ptr], ptr)
get_ball = bind("qqbar_get_arb", [ptr, ptr, slong])
ball_str = bind("arb_get_str", [ptr, slong, ulong], ptr)


def _integer(n):
    """Convert an integer without overflowing the machine-word interface."""
    n = int(n)
    if -(1 << 63) <= n < (1 << 63):
        return A(n)
    value = A()
    for digit in str(abs(n)):
        value = value * 10 + int(digit)
    return -value if n < 0 else value


def _string(buffer):
    try:
        return C.string_at(buffer).decode("ascii")
    finally:
        free(buffer)


def _ball_text(value, bits, digits):
    ball = ball_alloc(1)
    try:
        get_ball(ball, value.p, bits)
        return _string(ball_str(ball, digits, 0))
    finally:
        ball_clear(ball, 1)


class A:
    """A real algebraic number with cached root notation and approximation."""

    __slots__ = ("_float", "_text", "p")

    def __init__(self, value=0):
        self.p = alloc(1)
        self._text = self._float = None
        if isinstance(value, A):
            set_value(self.p, value.p)
        elif isinstance(value, int) and -(1 << 63) <= value < (1 << 63):
            set_si(self.p, value)
        else:
            q = Fraction(value)
            exact = _integer(q.numerator) / _integer(q.denominator)
            set_value(self.p, exact.p)

    # Cached roots can outlive the module globals at worker shutdown. Retain
    # the native deallocator for the lifetime of the method itself.
    def __del__(self, _clear=clear):
        if getattr(self, "p", None):
            _clear(self.p, 1)
            self.p = None

    def __reduce__(self):
        # Copying the raw address would give two objects ownership of one qqbar.
        raise TypeError("Copy with A(value) or serialize with value.text()")

    def _binary(self, other, operation):
        if not isinstance(other, A):
            other = A(other)
        if operation is _divide and not other:
            raise ZeroDivisionError
        out = A()
        operation(out.p, self.p, other.p)
        return out

    def __add__(self, other):
        return self._binary(other, _plus)

    __radd__ = __add__

    def __sub__(self, other):
        return self._binary(other, _minus)

    def __rsub__(self, other):
        return A(other) - self

    def __mul__(self, other):
        return self._binary(other, _times)

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self._binary(other, _divide)

    def __rtruediv__(self, other):
        return A(other) / self

    def __neg__(self):
        out = A()
        negative(out.p, self.p)
        return out

    def sign(self):
        return sgn(self.p)

    def __bool__(self):
        return self.sign() != 0

    def __eq__(self, other):
        if not isinstance(other, A):
            other = A(other)
        return bool(equal(self.p, other.p))

    def sqrt(self):
        if self.sign() < 0:
            raise ValueError("Negative real square root")
        out = A()
        root(out.p, self.p, 2)
        return out

    def degree(self):
        return degree_fn(self.p)

    def text(self):
        """Serialize exactly by the minimal polynomial and FLINT's root index."""
        if self._text is None:
            expr = expr_alloc(1)
            try:
                expr_root(expr, self.p)
                self._text = _string(expr_str(expr))
            finally:
                expr_clear(expr, 1)
        return self._text

    def __float__(self):
        if self._float is None:
            # Keep the same 18-digit midpoint used for coordinate recognition.
            self._float = float(midpoint(self, 128, 18))
        return self._float

    __repr__ = text


def arb_of(x, prec=None):
    """Enclose the exact scalar in an Arb ball, retaining the full radius."""
    if not isinstance(x, A):
        x = A(x)
    bits = int(prec or flint.ctx.prec)
    text = _ball_text(x, bits, bits * 30103 // 100000 + 8)
    with flint.ctx.workprec(bits):
        return flint.arb(text)


@lru_cache(None)
def cosine(p, q):
    """cos(pπ/q) for the small integer ratios of regular polygons."""
    if q <= 0:
        raise ValueError("Expected a positive denominator")
    out = A()
    cos_pi(out.p, p, q)
    return out


@lru_cache(None)
def sine(p, q):
    """sin(pπ/q) for the small integer ratios of regular polygons."""
    if q <= 0:
        raise ValueError("Expected a positive denominator")
    out = A()
    sin_pi(out.p, p, q)
    return out


@lru_cache(None)
def chord(n, k):
    """Squared distance between vertices k steps apart in a unit n-gon."""
    k = min(k % n, (-k) % n)
    if k == 0:
        return A(0)
    if k == 1:
        return A(1)
    return (1 - cosine(2 * k, n)) / (1 - cosine(2, n))


# Vector operations are shared by exact and interval arithmetic.
def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def scale(a, b):
    return tuple(x * b for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y * w - z * v, z * u - x * w, x * v - y * u


def norm(a):
    """Squared Euclidean norm."""
    return dot(a, a)


def det(a, b, c):
    return dot(a, cross(b, c))


_acb_alloc = bind("_acb_vec_init", [slong], ptr)
_acb_clear = bind("_acb_vec_clear", [ptr, slong])
_acb_set = bind("acb_set_arb", [ptr, ptr])
_read_ball = bind("arb_set_str", [ptr, C.c_char_p, slong], C.c_int)
_guess = bind("qqbar_guess", [ptr, ptr, slong, slong, C.c_int, slong], C.c_int)
_is_real = bind("qqbar_is_real", [ptr], C.c_int)
_formula = bind("qqbar_get_fexpr_formula", [ptr, ptr, ulong], C.c_int)


def propose(text, precision, degree, bits):
    """Guess an algebraic number from a numerical enclosure. Callers must prove it."""
    raw, z = ball_alloc(1), _acb_alloc(1)
    try:
        if _read_ball(raw, text.encode("ascii"), precision):
            raise ArithmeticError("Invalid Arb enclosure")
        _acb_set(z, raw)
        value = A()
        if _guess(value.p, z, degree, bits, 0, precision) and _is_real(value.p):
            return value
        return None
    finally:
        _acb_clear(z, 1)
        ball_clear(raw, 1)


def formula(value, flags):
    """Return a proposed symbolic formula in FLINT's expression language."""
    expression = expr_alloc(1)
    try:
        if _formula(expression, value.p, flags):
            return _string(expr_str(expression))
    finally:
        expr_clear(expression, 1)


def midpoint(value, bits, digits):
    """Decimal midpoint for numerical proposals only."""
    text = _ball_text(value, bits, digits)
    return re.search(r"[-+]?\d+(?:\.\d*)?(?:e[-+]?\d+)?", text).group()
