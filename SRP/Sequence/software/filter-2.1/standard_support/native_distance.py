"""Optional checked C++ accelerator for the integer distance certificate."""
from array import array
import ctypes
from functools import lru_cache
from hashlib import sha256
from itertools import chain, combinations
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

from . import certificates as c


@lru_cache(maxsize=1)
def native():
    """Missing compiler, unsupported wide integers or cache failures are benign."""
    try:
        import fcntl
        compiler = shutil.which(os.environ.get('CXX', 'c++'))
        if not compiler or array('q').itemsize != 8:
            return None
        source = Path(__file__).with_name('distance.cpp')
        flags = ['-std=c++17', '-O3', '-fPIC',
                 '-dynamiclib' if platform.system() == 'Darwin' else '-shared']
        identity = (compiler, platform.system(), platform.machine(), flags)
        key = sha256(source.read_bytes() + repr(identity).encode()).hexdigest()
        cache = Path(os.environ.get('XDG_CACHE_HOME', Path.home()/'.cache')) / 'srp-filter-2.1'
        cache.mkdir(parents=True, exist_ok=True, mode=0o700)
        binary = cache / ('distance-' + key + '.so')
        if not binary.exists():
            with binary.with_suffix('.lock').open('a') as lock:
                fcntl.flock(lock, fcntl.LOCK_EX)
                if not binary.exists():
                    with tempfile.TemporaryDirectory(dir=cache) as tmp:
                        target = Path(tmp)/binary.name
                        subprocess.run([compiler,*flags,str(source),'-o',str(target)], check=True,
                                       capture_output=True)
                        target.replace(binary)
        fn = ctypes.CDLL(str(binary)).srp_distance_bound
        num, ptr = ctypes.c_int, ctypes.c_void_p
        fn.argtypes = (num,num,num,ptr,num,ptr,num,num,ptr)
        fn.restype = num
        return fn
    except (ImportError, OSError, AttributeError, subprocess.SubprocessError):
        return None


@lru_cache(maxsize=16)
def _geometry(faces):
    """Pack the original exact hop bounds, chords and affine rows once per map."""
    hops = c.distances(faces)
    data = array('q', hops)
    def term(i,j,interval):
        lo,hi = interval
        data.extend((i,j,*divmod(lo,1<<60),*divmod(hi,1<<60)))
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            term(f[i],f[j],c.chord(len(f),j-i))
    chords = (len(data)-len(hops))//6
    rows = c.affine_rows(faces)
    for r,row in enumerate(rows):
        for i,interval in row.items():
            term(r,i,interval)
    return data,len(hops),chords,len(rows)


def bound(faces,u,v,lam,Y):
    """Return the reference endpoints, or None for arbitrary-precision fallback."""
    if (c.S,c.T) != (1<<70,1<<40) or type(u) is not int or type(v) is not int:
        return None
    fn = native()
    if fn is None:
        return None
    try:
        geometry,n,chords,rows = _geometry(tuple(map(tuple,faces)))
        if not (0<=u<v<=n<=256 and 1<=chords<=65536 and rows<=4096 and
                len(geometry)<1<<30 and len(lam)==chords and len(Y)==rows):
            return None
        weights = array('q',lam)
        weights.extend(chain.from_iterable(Y))
        if len(weights)!=chords+rows*n:
            return None
        result = ctypes.create_string_buffer(32)
        ok = fn(n,u,v,geometry.buffer_info()[0],len(geometry),
                weights.buffer_info()[0],chords,rows,result)
        if ok != 1:
            return None
        lo = int.from_bytes(result.raw[:16],sys.byteorder,signed=True)
        hi = int.from_bytes(result.raw[16:],sys.byteorder,signed=True)
        if lo<=hi:
            return lo//c.T,c.ceildiv(hi,c.T)
    except (ArithmeticError, TypeError, ValueError, ctypes.ArgumentError):
        pass
    return None
