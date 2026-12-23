"""C++17 local Gram check with an exact Python reference as fallback."""
import ctypes
import fcntl
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import os
import platform
import shutil
import subprocess
import tempfile

from . import local_gram as g


@lru_cache(maxsize=1)
def native():
    compiler = shutil.which(os.environ.get('CXX', 'c++'))
    if not compiler:
        return None
    source = Path(__file__).with_name('gram.cpp')
    flags = ['-std=c++17', '-O3', '-fPIC', '-dynamiclib' if platform.system() == 'Darwin' else '-shared']
    identity = [compiler, platform.system(), platform.machine(), *flags]
    key = sha256(source.read_bytes() + repr(identity).encode()).hexdigest()
    cache = Path(os.environ.get('XDG_CACHE_HOME', Path.home()/'.cache')) / 'srp-filter-2.1'
    cache.mkdir(parents=True, exist_ok=True, mode=0o700)
    binary = cache / ('gram-' + key + '.so')
    if not binary.exists():
        with binary.with_suffix('.lock').open('a') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if not binary.exists():
                with tempfile.TemporaryDirectory(dir=cache) as tmp:
                    target = Path(tmp)/binary.name
                    subprocess.run([compiler,*flags,str(source),'-o',str(target)],check=True)
                    target.replace(binary)
    fn = ctypes.CDLL(str(binary)).srp_local_gram
    num, buf, ptr = ctypes.c_int, ctypes.c_char_p, ctypes.POINTER
    fn.argtypes = (num, buf, num, buf, ptr(ctypes.c_int64), num, ptr(num), ptr(num))
    fn.restype = num
    cosines = [(0,0)]*3 + [g.cosine(n) for n in range(3,12)]
    constants = (ctypes.c_int64 * 24)(*(x for interval in cosines for x in interval))
    return fn, constants


def check(faces):
    backend = native()
    if backend is None:
        return None
    try:
        sizes = bytes(map(len, faces))
        vertices = b''.join(map(bytes, faces))
    except (ValueError, OverflowError, TypeError):
        return None
    fn, cosines = backend
    rounds, checks = ctypes.c_int(), ctypes.c_int()
    code = fn(len(sizes), sizes, len(vertices), vertices, cosines, 32,
              ctypes.byref(rounds), ctypes.byref(checks))
    if code not in range(5):
        return None
    reason = ('unresolved', 'inconsistent_Gram_bounds', 'negative_3x3_Gram_minor',
              'nonzero_4x4_Gram_determinant', 'round_limit')[code]
    excluded = code in (1,2,3)
    return dict(excluded=excluded, reason=reason, status='NO' if excluded else 'UNKNOWN',
                checks=checks.value, rounds=rounds.value, resource_limited=code==4,
                resource_reasons=[reason] if code==4 else [], filtering_complete=code!=4)
