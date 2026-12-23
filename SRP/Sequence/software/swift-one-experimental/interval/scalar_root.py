"""Convert a verified quadratic extension element into one real qqbar."""

import ctypes as C
from functools import lru_cache
from pathlib import Path
import subprocess
import sys
import tempfile
from flint import fmpq_poly as P, ctx
from geo_lib.algebraic import A, arb_of, lib, libs


@lru_cache(None)
def bridge():
    src = Path(__file__).resolve().parents[1] / "vendor/one_parameter/roots_native.c"
    include = next(
        p
        for p in map(
            Path,
            (
                Path(sys.prefix).resolve().parent / "include",
                "/opt/homebrew/include",
                "/usr/local/include",
                "/usr/include",
            ),
        )
        if (p / "flint/qqbar.h").is_file()
    )
    target = Path(libs[0]).resolve()
    version = C.string_at(C.addressof(C.c_char.in_dll(lib, "flint_version")))
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "roots.so"
        flags = (
            ["-dynamiclib", "-Wl,-headerpad_max_install_names"]
            if sys.platform == "darwin"
            else ["-shared"]
        )
        subprocess.run(
            [
                "cc",
                "-O2",
                "-fPIC",
                *flags,
                "-I" + str(include),
                str(src),
                str(target),
                "-o",
                str(binary),
            ],
            check=True,
        )
        if sys.platform == "darwin":
            name = (
                subprocess.check_output(["otool", "-D", target], text=True).splitlines()[1].strip()
            )
            subprocess.run(["install_name_tool", "-change", name, target, binary], check=True)
        handle = C.CDLL(str(binary))
    p = C.c_void_p
    for name, params, res in [
        ("header_version", [], C.c_char_p),
        ("runtime_version", [], C.c_char_p),
        ("roots", [C.c_char_p], p),
        ("clear", [p], None),
        ("count", [p], C.c_long),
        ("real", [p, C.c_long], C.c_int),
        ("copy", [p, C.c_long, p], C.c_int),
    ]:
        fn = getattr(handle, "srpr_" + name)
        fn.argtypes = params
        fn.restype = res
    if version != handle.srpr_header_version() or version != handle.srpr_runtime_version():
        raise ImportError("FLINT versions disagree")
    return handle


def identify(poly, box):
    dll = bridge()
    p = poly.numer()
    p = p // p.gcd(p.derivative())
    if p.degree() < 1 or not box.is_finite():
        raise ArithmeticError("invalid scalar equation")
    encoded = (str(len(p)) + "  " + " ".join(map(str, p))).encode()
    handle = dll.srpr_roots(encoded)
    if not handle:
        raise ArithmeticError("root isolation failed")
    matches = []
    try:
        if dll.srpr_count(handle) != p.degree():
            raise ArithmeticError("missing root")
        for i in range(p.degree()):
            if dll.srpr_real(handle, i):
                root = A()
                if not dll.srpr_copy(handle, i, root.p):
                    raise ArithmeticError("invalid root")
                if arb_of(root, 512).overlaps(box):
                    matches.append(root)
    finally:
        dll.srpr_clear(handle)
    if len(matches) != 1:
        raise ArithmeticError("ambiguous algebraic embedding")
    return matches[0]


def value(model, a, b, w):
    # The product of (t-a)^2-b²U over all conjugates of d has degree
    # 2 deg(m). Use t equal to the squared coordinate for nonunit w.
    m, U = model.m, model.U
    with ctx.workprec(768):
        center = model.ball(a) + model.ball(b) * model.ball(U).sqrt()
        if w != 1:
            center = center * model.ball(w).sqrt()
            a, b = ((a * a + b * b * U) * w) % m, (2 * a * b * w) % m
        B = (-2 * a) % m
        C = (a * a - b * b * U) % m
        # A monic modulus avoids any leading coefficient correction
        # if C+tB+t² drops degree at an interpolation node.
        monic = m / m[m.degree()]
        data = [monic.resultant(C + t * B + t * t) for t in range(2 * m.degree() + 1)]
        poly = P()
        basis = P([1])
        for i in range(len(data)):
            poly += basis * data[0]
            data = [v - u for u, v in zip(data, data[1:])]
            basis = basis * P([-i, 1]) / (i + 1)
        if w != 1:
            poly = poly(P([0, 0, 1]))
        return identify(poly, center)
