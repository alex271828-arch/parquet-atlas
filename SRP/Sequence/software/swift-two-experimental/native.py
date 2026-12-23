"""Build and load Swift Two's interval extension with the Tor 1.0 ABI."""

import ctypes as C
from functools import lru_cache
from hashlib import sha256
import os
from pathlib import Path
import platform
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
TOR = HERE.parent / "tor-1.0"
FLAGS = ("-O3", "-std=c++17", "-Wall", "-fPIC", "-shared", "-fno-fast-math", "-ffp-contract=off")
Terminal = C.CFUNCTYPE(
    C.c_int, C.POINTER(C.c_double), C.POINTER(C.c_int), C.c_int, C.c_int, C.c_int, C.c_int
)
COUNTERS = (
    "cells",
    "nodes",
    "terminals",
    "closed_cells",
    "unresolved",
    "arc_crossings",
    "edge_piercings",
    "chain_crossings",
    "fold_crossings", "distance_rejections", "alternating_lifts", "max_depth", "work_limit",
    "open_quadrant", "open_x", "open_y",
)


@lru_cache(None)
def _version(compiler):
    return subprocess.check_output([compiler, "--version"])


def prepare():
    compiler = shutil.which(os.getenv("CXX", "c++"))
    if not compiler:
        raise RuntimeError("Swift Two requires a C++17 compiler")
    digest = sha256(repr((compiler, platform.machine(), platform.system(), FLAGS)).encode())
    digest.update(_version(compiler))
    for source in (
        HERE / "walk.cpp",
        HERE / "alternating.inc", HERE.parent / "swift-one-experimental/interval/strong.inc",
        HERE / "affine.inc",
        TOR / "walk_local.inc",
        TOR / "walk_surface.inc",
    ):
        digest.update(source.name.encode())
        digest.update(sha256(source.read_bytes()).digest())
    cache = Path(os.getenv("TOR_KERNEL_CACHE", Path.home() / ".cache/srp-tor"))
    cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    if cache.stat().st_uid != os.getuid() or cache.stat().st_mode & 0o022:
        raise PermissionError("Use a private TOR_KERNEL_CACHE")
    target = cache / ("swift-two-" + digest.hexdigest() + ".so")
    if not target.is_file():
        with TemporaryDirectory(dir=cache) as temp:
            build = Path(temp) / "walk.so"
            subprocess.run([compiler, *FLAGS, str(HERE / "walk.cpp"), "-o", str(build)], check=True)
            build.replace(target)
    return target


@lru_cache(None)
def _load(path):
    search = C.CDLL(str(path)).tor_search
    search.argtypes = [C.c_char_p, C.c_double, Terminal, C.POINTER(C.c_uint64)]
    search.restype = C.c_int
    return search


def kernel():
    return _load(prepare())


def search(program, seconds, callback):
    """One process per worker. A callback exception cannot close a cell."""
    counts = (C.c_uint64 * len(COUNTERS))()
    errors = []

    def safe(*args):
        try:
            return callback(*args)
        except BaseException as exc:
            errors.append(exc)
            return -1

    status = kernel()(program.encode("ascii"), seconds, Terminal(safe), counts)
    if errors:
        raise errors[0]
    if status in (2, 3):
        raise TimeoutError("walk")
    if status not in (0, 1, 5):
        raise ArithmeticError("interval kernel could not verify a step")
    coverage = dict(zip(COUNTERS, counts))
    if status == 0 and (not coverage["cells"] or coverage["unresolved"]):
        raise ArithmeticError("inconsistent interval coverage")
    return status == 0, coverage
