"""Exact real polynomial roots and data-only qqbar checkpoint decoding.

Factorization precedes algebraic conversion. Multiplicities are recorded but
parameter values are returned once. The native adapter links to the exact FLINT
library already used by A; matching header/runtime versions are checked before
any value crosses the opaque-pointer boundary. Root indices are interpreted by
FLINT itself, never transferred to SymPy's different root ordering.
"""
from pathlib import Path
from functools import lru_cache,cmp_to_key
from hashlib import sha256
from time import monotonic
import ctypes as C
import json,os,re,subprocess,sys,tempfile,platform
from flint import fmpz_poly
from . import metric
import algebraic as algebraic
A=metric.A
_LIB=None

def library():
    global _LIB
    if _LIB is not None:return _LIB
    source=Path(__file__).with_name('roots_native.c')
    include=next((p for p in (Path('/opt/homebrew/include'),Path('/usr/local/include'),Path('/usr/include')) if (p/'flint/qqbar.h').exists()),None)
    if include is None:raise ImportError('Exact root bridge needs matching FLINT development headers')
    header=(include/'flint/flint.h').read_text()
    version=re.search(r'#define\s+FLINT_VERSION\s+"([^"]+)"',header)
    target=Path(algebraic.libs[0]).resolve()
    runtime=C.c_char.in_dll(algebraic.lib,'flint_version')
    runtime_version=C.string_at(C.addressof(runtime)).decode()
    if not version or version[1]!=runtime_version:raise ImportError('Exact-root FLINT header/library versions differ')
    h=sha256(source.read_bytes())
    for name in ('flint.h','fmpz_poly.h','fexpr.h','fexpr_builtin.h','qqbar.h','fmpz_types.h','acb.h','arb.h'):
        h.update((include/'flint'/name).read_bytes())
    h.update(str(target).encode());h.update(str((target.stat().st_size,target.stat().st_mtime_ns,platform.platform())).encode())
    directory=Path(tempfile.gettempdir())/('srp-exact-roots-'+str(os.getuid()));directory.mkdir(exist_ok=True)
    binary=directory/(h.hexdigest()[:24]+('.dylib' if sys.platform=='darwin' else '.so'))
    if not binary.exists():
        pending=binary.with_name(binary.name+f'.{os.getpid()}.tmp')
        command=['cc','-O2','-dynamiclib' if sys.platform=='darwin' else '-shared','-fPIC','-I'+str(include),str(source),str(target),'-o',str(pending)]
        if sys.platform=='darwin':command.insert(2,'-Wl,-headerpad_max_install_names')
        subprocess.run(command,check=True,capture_output=True,timeout=15)
        if sys.platform=='darwin':
            # Wheels can retain a build-machine dylib install name. Rewrite only
            # this new adapter's dependency to the loaded library's exact path.
            lines=subprocess.check_output(['otool','-D',str(target)],text=True).splitlines()
            install_name=lines[1].strip()
            subprocess.run(['install_name_tool','-change',install_name,str(target),str(pending)],check=True,capture_output=True,timeout=10)
        pending.replace(binary)
    lib=C.CDLL(str(binary));ptr=C.c_void_p
    for name,args,result in [('header_version',[],C.c_char_p),('runtime_version',[],C.c_char_p),('roots',[C.c_char_p],ptr),('clear',[ptr],None),('count',[ptr],C.c_long),('real',[ptr,C.c_long],C.c_int),('copy',[ptr,C.c_long,ptr],C.c_int),('parse',[C.c_char_p,C.c_long,ptr],C.c_int)]:
        f=getattr(lib,'srpr_'+name);f.argtypes=args;f.restype=result
    if lib.srpr_header_version()!=lib.srpr_runtime_version() or lib.srpr_runtime_version().decode()!=runtime_version:raise ImportError('Exact root bridge loaded a different FLINT version')
    # Exercise the pointer boundary and FLINT root-index interpretation on both
    # conjugates before using it on input-derived equations.
    for x in (A(2).sqrt(),-A(2).sqrt(),A(7)/3):
        q=_parse(x.text(),lib)
        if q!=x:raise ImportError('Exact root bridge arithmetic interoperability check failed')
    _LIB=lib
    return lib

def _polynomial(coeffs):
    cs=[int(c) for c in coeffs]
    while cs and not cs[-1]:cs.pop()
    return cs

def _polytext(cs):return (str(len(cs))+'  '+' '.join(map(str,cs))).encode()

def _parse(text,lib):
    m=re.fullmatch(r'PolynomialRootIndexed\(List\(([-0-9, ]+)\), ([0-9]+)\)',text)
    if not m:raise ValueError('Unsupported exact algebraic checkpoint scalar')
    cs=_polynomial(m[1].split(','));index=int(m[2]);q=A()
    if not 1<=index<len(cs):raise ValueError('Algebraic root index out of range')
    if not lib.srpr_parse(_polytext(cs),index,q.p):raise ValueError('Invalid or nonreal algebraic checkpoint scalar')
    return q

@lru_cache(maxsize=4096)
def parse(text):
    """Decode only A.text's integer-polynomial/index format; never eval text."""
    return _parse(text,library())

def real_roots_with_coverage(coeffs,deadline=None):
    cs=_polynomial(coeffs)
    if not cs:raise ValueError('Zero polynomial has no finite root cover')
    if len(cs)==1:return [],dict(degree=0,factors=[],complex_roots=0,real_roots=0)
    p=fmpz_poly(cs);_,factors=p.factor();out=[];records=[];complex_count=0
    lib=library()
    for factor,multiplicity in factors:
        if deadline is not None and monotonic()>=deadline:raise TimeoutError('exact root work allowance')
        coeff=[int(c) for c in factor];degree=factor.degree();handle=lib.srpr_roots(_polytext(coeff))
        if not handle:raise ArithmeticError('Exact root construction failed')
        real_count=0
        try:
            if lib.srpr_count(handle)!=degree:raise ArithmeticError('Incomplete algebraic factor root cover')
            for i in range(degree):
                if lib.srpr_real(handle,i):
                    q=A()
                    if not lib.srpr_copy(handle,i,q.p):raise ArithmeticError('Exact real root copy failed')
                    out.append(q);real_count+=1
        finally:lib.srpr_clear(handle)
        records.append(dict(coefficients=list(map(str,coeff)),degree=degree,multiplicity=multiplicity,real_roots=real_count))
        complex_count+=degree*multiplicity
    if complex_count!=p.degree():raise ArithmeticError('Factor root multiplicities do not cover polynomial degree')
    # Compare in the real embedding. Forming a-b first can construct a
    # compositum of unrelated large number fields just to sort two roots.
    compare=algebraic.bind('qqbar_cmp_re',[algebraic.ptr,algebraic.ptr],C.c_int)
    out.sort(key=cmp_to_key(lambda a,b:compare(a.p,b.p)))
    if any(a==b for a,b in zip(out,out[1:])):raise ArithmeticError('Factorization returned duplicate distinct roots')
    return out,dict(degree=p.degree(),factors=records,complex_roots=complex_count,real_roots=len(out))

def real_roots(coeffs,deadline=None):return real_roots_with_coverage(coeffs,deadline)[0]
roots=real_roots
