"""Build and load Swift One's interval extension with the Tor 1.0 ABI."""

import ctypes as C
from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
from hashlib import sha256
import os
from pathlib import Path
import platform
import shutil
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
TOR = HERE.parents[1] / "tor-1.0"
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
    "fold_crossings",
)


@lru_cache(None)
def _version(compiler):
    return subprocess.check_output([compiler, "--version"])


def prepare():
    compiler = shutil.which(os.getenv("CXX", "c++"))
    if not compiler:
        raise RuntimeError("Swift One requires a C++17 compiler")
    digest = sha256(repr((compiler, platform.machine(), platform.system(), FLAGS)).encode())
    digest.update(_version(compiler))
    for source in (
        HERE / "walk.cpp",
        HERE / "strong.inc",
        TOR / "walk_taylor.inc",
        TOR / "walk_local.inc",
        TOR / "walk_surface.inc",
    ):
        digest.update(source.name.encode())
        digest.update(sha256(source.read_bytes()).digest())
    cache = Path(os.getenv("TOR_KERNEL_CACHE", Path.home() / ".cache/srp-tor"))
    cache.mkdir(mode=0o700, parents=True, exist_ok=True)
    if cache.stat().st_uid != os.getuid() or cache.stat().st_mode & 0o022:
        raise PermissionError("Use a private TOR_KERNEL_CACHE")
    target = cache / ("swift-one-" + digest.hexdigest() + ".so")
    if not target.is_file():
        with TemporaryDirectory(dir=cache) as temp:
            build = Path(temp) / "walk.so"
            subprocess.run([compiler, *FLAGS, str(HERE / "walk.cpp"), "-o", str(build)], check=True)
            build.replace(target)
    return target


@lru_cache(None)
def _load(path, limited=False):
    lib = C.CDLL(str(path))
    search = lib.tor_search_limited if limited else lib.tor_search
    search.argtypes = [C.c_char_p, C.c_double, Terminal, C.POINTER(C.c_uint64)]
    if limited:
        search.argtypes = [*search.argtypes, C.c_uint64]
    search.restype = C.c_int
    return search


def kernel():
    return _load(prepare())


_limit = ContextVar("swift_one_visit_limit", default=0)


@contextmanager
def visit_limit(nodes):
    """Limit one traversal without changing Tor's callback interface or program."""
    if type(nodes) is not int or not 0 <= nodes < 2**64:
        raise ValueError("Invalid visit limit")
    token = _limit.set(nodes)
    try:
        yield
    finally:
        _limit.reset(token)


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

    limit = _limit.get()
    args = program.encode("ascii"), seconds, Terminal(safe), counts
    status = _load(prepare(), True)(*args, limit) if limit else kernel()(*args)
    if errors:
        raise errors[0]
    if status in (2, 3):
        raise TimeoutError("walk")
    if status == 5 and limit and counts[1] == limit:
        # The search stopped before a full tree was constructed. Never
        # interpret the number of unresolved leaves in a partial tree.
        return False, dict(zip(COUNTERS, counts), work_limit=1)
    if status not in (0, 1):
        raise ArithmeticError("interval kernel could not verify a step")
    coverage = dict(zip(COUNTERS, counts))
    if status == 0 and (not coverage["cells"] or coverage["unresolved"]):
        raise ArithmeticError("inconsistent interval coverage")
    return status == 0, coverage
