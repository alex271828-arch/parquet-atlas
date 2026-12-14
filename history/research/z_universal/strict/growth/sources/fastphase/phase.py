"""Optional speedup for the exact pass Z phase-I oracle.

Call install() in the parent before forking, or pass install(path) a library
built with c++ -O3 -std=c++17 -fPIC -shared phase.cpp -o phase.so.
Only an exact Python check of the witness can return a verdict.
"""
from array import array
from ctypes import CDLL, c_int, c_void_p
from functools import lru_cache
from itertools import chain
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / 'openings'))
try:
    import lengths
finally:
    sys.path.pop(0)

_original = lengths._phase_one
_native = None


@lru_cache(None)
def _load(path):
    if path is None:
        with TemporaryDirectory() as directory:
            name = Path(directory) / 'phase.so'
            subprocess.run([*shlex.split(os.environ.get('CXX', 'c++')), '-std=c++17',
                            '-O3', '-fPIC', '-shared', HERE / 'phase.cpp', '-o', name],
                           check=True)
            lib = CDLL(str(name))
    else:
        lib = CDLL(str(Path(path).resolve()))
    fn = lib.phase_one
    fn.argtypes = (c_int, c_int, c_void_p, c_void_p)
    fn.restype = c_int
    return fn


def _phase_one(columns):
    """Same integer-column interface as lengths._phase_one."""
    n = len(columns)
    m = len(columns[0]) if n else 0
    if any(len(c) != m for c in columns):
        raise ValueError('ragged columns')
    answer = -1
    if _native is not None and 0 < min(m,n) and max(m,n) <= 512:
        try:
            data = array('q', chain.from_iterable(columns))
        except OverflowError:
            pass
        else:
            if data.itemsize == 8 and len(data) == n*m:
                out = array('q', [0]) * max(m,n)
                answer = _native(n, m, data.buffer_info()[0], out.buffer_info()[0])
    if answer == -1:
        yes, witness = _original(columns)
    else:
        yes = bool(answer)
        witness = out[:n if yes else m].tolist()
    if not lengths._verified(columns, yes, witness):
        raise ArithmeticError('invalid phase-I witness')
    return yes, witness


def install(path=None):
    """Patch the shared solver and the existing propagation import, if any."""
    global _native
    _native = _load(path)
    lengths._phase_one = _phase_one
    if 'propagation' in sys.modules:
        sys.modules['propagation']._phase_one = _phase_one
