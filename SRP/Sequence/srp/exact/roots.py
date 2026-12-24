"""Read indexed algebraic roots in the conjugate order used by Swift."""

import ctypes as C
import os
import platform
import re
import subprocess
import sys
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

from . import algebraic
from .algebraic import A


@lru_cache(maxsize=1)
def library():
    source = Path(__file__).with_name("roots.c")
    search = (Path("/opt/homebrew/include"), Path("/usr/local/include"), Path("/usr/include"))
    if "FLINT_INCLUDE" in os.environ:
        search = (Path(os.environ["FLINT_INCLUDE"]),)
    include = next((p for p in search if (p / "flint/qqbar.h").is_file()), None)
    if include is None:
        raise ImportError("Exact root bridge needs matching FLINT development headers")
    header = (include / "flint/flint.h").read_text()
    version = re.search(r'#define\s+FLINT_VERSION\s+"([^"]+)"', header)
    target = Path(algebraic.libs[0]).resolve()
    runtime = C.c_char.in_dll(algebraic.lib, "flint_version")
    runtime_version = C.string_at(C.addressof(runtime)).decode()
    if not version or version[1] != runtime_version:
        raise ImportError("Exact-root FLINT header/library versions differ")
    h = sha256(source.read_bytes())
    for name in (
        "flint.h",
        "fmpz_poly.h",
        "fexpr.h",
        "fexpr_builtin.h",
        "qqbar.h",
        "fmpz_types.h",
        "acb.h",
        "arb.h",
    ):
        h.update((include / "flint" / name).read_bytes())
    h.update(str(target).encode())
    h.update(
        str((target.stat().st_size, target.stat().st_mtime_ns, platform.platform())).encode()
    )
    directory = Path.home() / ".cache" / "srp" / "roots"
    directory.mkdir(parents=True, exist_ok=True, mode=0o700)
    info = directory.stat()
    if info.st_uid != os.getuid() or info.st_mode & 0o022:
        raise PermissionError(f"Expected a private cache at {directory}")
    binary = directory / (h.hexdigest()[:24] + (".dylib" if sys.platform == "darwin" else ".so"))
    if not binary.exists():
        pending = binary.with_name(binary.name + f".{os.getpid()}.tmp")
        command = [
            "cc",
            "-O2",
            "-dynamiclib" if sys.platform == "darwin" else "-shared",
            "-fPIC",
            "-I" + str(include),
            str(source),
            str(target),
            "-o",
            str(pending),
        ]
        if sys.platform == "darwin":
            command.insert(2, "-Wl,-headerpad_max_install_names")
        subprocess.run(command, check=True, capture_output=True, timeout=15)
        if sys.platform == "darwin":
            # Wheels can retain a build-machine dylib install name. Rewrite only
            # this new adapter's dependency to the loaded library's exact path.
            lines = subprocess.check_output(["otool", "-D", str(target)], text=True).splitlines()
            install_name = lines[1].strip()
            subprocess.run(
                ["install_name_tool", "-change", install_name, str(target), str(pending)],
                check=True,
                capture_output=True,
                timeout=10,
            )
        pending.replace(binary)
    lib = C.CDLL(str(binary))
    ptr = C.c_void_p
    for name, args, result in [
        ("header_version", [], C.c_char_p),
        ("runtime_version", [], C.c_char_p),
        ("parse", [C.c_char_p, C.c_long, ptr], C.c_int),
    ]:
        f = getattr(lib, "srpr_" + name)
        f.argtypes = args
        f.restype = result
    if (
        lib.srpr_header_version() != lib.srpr_runtime_version()
        or lib.srpr_runtime_version().decode() != runtime_version
    ):
        raise ImportError("Exact root bridge loaded a different FLINT version")
    # Exercise the pointer boundary and FLINT root-index interpretation on both
    # conjugates before using it on input-derived equations.
    for x in (A(2).sqrt(), -A(2).sqrt(), A(7) / 3):
        q = _parse(x.text(), lib)
        if q != x:
            raise ImportError("Exact root bridge arithmetic interoperability check failed")
    return lib


@lru_cache(maxsize=8192)
def root_data(text):
    """Return ascending integer coefficients and the one-based root index."""
    match = re.fullmatch(r"PolynomialRootIndexed\(List\(([-0-9, ]+)\),\s*(\d+)\)", text)
    if not match:
        raise ValueError("Expected a FLINT indexed algebraic root")
    coeffs = tuple(map(int, match[1].split(",")))
    index = int(match[2])
    if not coeffs[-1] or not 1 <= index < len(coeffs):
        raise ValueError("Invalid degree or algebraic root index")
    return coeffs, index


def _parse(text, lib):
    cs, index = root_data(text)
    polynomial = (str(len(cs)) + "  " + " ".join(map(str, cs))).encode()
    q = A()
    if not lib.srpr_parse(polynomial, index, q.p):
        raise ValueError("Invalid or nonreal algebraic scalar")
    return q


@lru_cache(maxsize=4096)
def parse(text):
    """Reconstruct the exact real value of an indexed root."""
    return _parse(text, library())
