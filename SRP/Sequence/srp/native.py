"""Build the C++17 kernels for Filter and Swift in a private local cache."""

import ctypes
import os
import platform
import shutil
import subprocess
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory


@lru_cache(None)
def library(source: Path, *headers: str, bins=None):
    """Load a shared kernel once per process and discretization."""
    flags = () if bins is None else (f"-DNBIN={bins}",)
    return ctypes.CDLL(str(build(source, *headers, shared=True, flags=flags)))


@lru_cache(None)
def _compiler_version(compiler):
    return subprocess.check_output([compiler, "--version"])


def build(source: Path, *headers: str, shared=False, flags=()) -> Path:
    """Bind the binary to the compiler, platform, flags, source and all local headers.

    Header names are relative to the translation unit. Concurrent workers
    can build the same binary. Each publishes only its finished file.
    """
    compiler = shutil.which(os.environ.get("CXX", "c++"))
    if not compiler:
        raise RuntimeError("A C++17 compiler is required")
    system = platform.system()
    options = ["-O3", "-std=c++17", "-fno-fast-math", "-ffp-contract=off", *flags]
    if shared:
        options.extend(("-fPIC", "-dynamiclib" if system == "Darwin" else "-shared"))
    source = source.resolve()
    key = sha256(
        repr((compiler, system, platform.machine(), options, source.name, headers)).encode()
    )
    key.update(_compiler_version(compiler))
    for path in (source, *(source.parent / h for h in headers)):
        key.update(sha256(path.read_bytes()).digest())

    cache = Path(os.getenv("SRP_KERNEL_CACHE", Path.home() / ".cache/srp/kernels")).resolve()
    cache.mkdir(parents=True, mode=0o700, exist_ok=True)
    mode = cache.stat()
    if mode.st_uid != os.getuid() or mode.st_mode & 0o022:
        raise PermissionError("Use a private SRP_KERNEL_CACHE directory")
    suffix = ".so" if shared else ""
    target = cache / f"{source.stem}-{key.hexdigest()}{suffix}"
    if not target.is_file():
        with TemporaryDirectory(dir=cache) as folder:
            tmp = Path(folder) / target.name
            subprocess.run([compiler, *options, source, "-o", tmp], check=True)
            tmp.replace(target)
    return target
