"""Per-host C++ build. Each single-threaded worker reuses its loaded library."""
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
FLAGS = ('-O3', '-std=c++17', '-Wall', '-fPIC', '-shared', '-fno-fast-math', '-ffp-contract=off')
Terminal = C.CFUNCTYPE(C.c_int, C.POINTER(C.c_double), C.POINTER(C.c_int),
                       C.c_int, C.c_int, C.c_int, C.c_int)


@lru_cache(None)
def prepare():
    compiler = shutil.which(os.getenv('CXX','c++'))
    if not compiler:
        raise RuntimeError('Tor requires a C++17 compiler')
    digest = sha256(str((compiler, platform.machine(), platform.system(), FLAGS)).encode())
    digest.update(subprocess.check_output([compiler,'--version']))
    for file in ('walk.cpp','walk_surface.inc','walk_taylor.inc','walk_local.inc'):
        digest.update((HERE/file).read_bytes())
    path = Path(os.getenv('TOR_KERNEL_CACHE', Path.home()/'.cache/srp-tor'))
    path.mkdir(mode=0o700, parents=True, exist_ok=True)
    if path.stat().st_uid != os.getuid() or path.stat().st_mode & 0o022:
        raise PermissionError('Use a private TOR_KERNEL_CACHE')
    target = path / (digest.hexdigest()+'.so')
    if not target.is_file():
        with TemporaryDirectory(dir=path) as tmp:
            build = Path(tmp)/'walk.so'
            subprocess.run([compiler,*FLAGS,str(HERE/'walk.cpp'),'-o',str(build)],check=True)
            build.replace(target)
    return target


@lru_cache(None)
def kernel():
    lib = C.CDLL(str(prepare()))
    search = lib.tor_search
    search.argtypes = [C.c_char_p,C.c_double,Terminal,C.POINTER(C.c_uint64)]
    search.restype = C.c_int
    return search


def search(program, seconds, callback):
    counts = (C.c_uint64*9)()
    errors = []
    def safe(*args):
        try:
            return callback(*args)
        except BaseException as exc:
            errors.append(exc)
            return -1
    status = kernel()(program.encode('ascii'), seconds, Terminal(safe), counts)
    if errors:
        raise errors[0]
    if status == 4:
        raise ArithmeticError('interval kernel could not verify a step')
    if status in (2,3):
        raise TimeoutError('walk')
    return status == 0, dict(zip(('cells','nodes','terminals','closed_cells','unresolved',
                                  'arc_crossings','edge_piercings','chain_crossings','fold_crossings'),counts))
