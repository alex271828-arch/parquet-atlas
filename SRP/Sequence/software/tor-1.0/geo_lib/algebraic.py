"""Thin ownership-safe wrapper around FLINT's public qqbar C API.

Uses exported vector allocators, so no C struct layout is assumed. Every value
is an exact real algebraic number. Docs: https://flintlib.org/doc/qqbar.html
Validated ABI target: FLINT 3.6.0 bundled with python-flint 0.9.0 on this Mac.
"""
import ctypes as C
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import re,flint

# Load the same FLINT distribution as python-flint. Wheel layouts on
# macOS and Linux differ. Do not silently select another system ABI.
root_dir = Path(flint.__file__).resolve().parent
libs = list((root_dir / '.dylibs').glob('libflint.*.dylib'))
if not libs:
    libs = list((root_dir.parent / 'python_flint.libs').glob('libflint*.so*'))
if len(libs)!=1:raise ImportError('Expected bundled FLINT shared library')
lib=C.CDLL(str(libs[0]));ptr=C.c_void_p;slong=C.c_long;ulong=C.c_ulong

def bind(name,args,result=None):
    f=getattr(lib,name);f.argtypes=args;f.restype=result;return f
alloc=bind('_qqbar_vec_init',[slong],ptr);clear=bind('_qqbar_vec_clear',[ptr,slong])
set_si=bind('qqbar_set_si',[ptr,slong]);set_value=bind('qqbar_set',[ptr,ptr])
ops={s:bind('qqbar_'+s,[ptr,ptr,ptr]) for s in ['add','sub','mul','div']}
negative=bind('qqbar_neg',[ptr,ptr]);root=bind('qqbar_root_ui',[ptr,ptr,ulong])
sgn=bind('qqbar_sgn_re',[ptr],C.c_int);equal=bind('qqbar_equal',[ptr,ptr],C.c_int)
cos_pi=bind('qqbar_cos_pi',[ptr,slong,ulong]);sin_pi=bind('qqbar_sin_pi',[ptr,slong,ulong])
expr_alloc=bind('_fexpr_vec_init',[slong],ptr);expr_clear=bind('_fexpr_vec_clear',[ptr,slong])
expr_root=bind('qqbar_get_fexpr_root_indexed',[ptr,ptr]);expr_str=bind('fexpr_get_str',[ptr],ptr)
free=bind('flint_free',[ptr]);ball_alloc=bind('_arb_vec_init',[slong],ptr);ball_clear=bind('_arb_vec_clear',[ptr,slong])
get_ball=bind('qqbar_get_arb',[ptr,ptr,slong]);ball_str=bind('arb_get_str',[ptr,slong,ulong],ptr)
degree_fn=bind('qqbar_degree',[ptr],slong)

class A:
    __slots__=('p','_text','_float')
    def __init__(self,value=0):
        self.p=alloc(1);self._text=None;self._float=None
        if isinstance(value,A):set_value(self.p,value.p)
        elif isinstance(value,int) and -(1<<63)<=value<(1<<63):set_si(self.p,value)
        else:
            q=Fraction(value)
            # Construct arbitrary integers from decimal digits using small constants.
            def integer(n):
                a=A(0)
                for digit in str(abs(n)):a=a*A(10)+A(int(digit))
                return -a if n<0 else a
            a=integer(q.numerator)/integer(q.denominator);set_value(self.p,a.p)
    def __del__(self):
        if getattr(self,'p',None):clear(self.p,1);self.p=None
    def operation(self,other,kind):
        other=other if isinstance(other,A) else A(other)
        if kind=='div' and other.sign()==0:raise ZeroDivisionError
        out=A();ops[kind](out.p,self.p,other.p);return out
    def __add__(self,other):return self.operation(other,'add')
    __radd__=__add__
    def __sub__(self,other):return self.operation(other,'sub')
    def __rsub__(self,other):return A(other)-self
    def __mul__(self,other):return self.operation(other,'mul')
    __rmul__=__mul__
    def __truediv__(self,other):return self.operation(other,'div')
    def __rtruediv__(self,other):return A(other)/self
    def __neg__(self):
        out=A();negative(out.p,self.p);return out
    def sign(self):return sgn(self.p)
    def __bool__(self):return self.sign()!=0
    def __eq__(self,other):
        other=other if isinstance(other,A) else A(other);return bool(equal(self.p,other.p))
    def sqrt(self):
        if self.sign()<0:raise ValueError('negative real square root')
        out=A();root(out.p,self.p,2);return out
    def degree(self):return int(degree_fn(self.p))
    def text(self):
        if self._text is None:
            e=expr_alloc(1)
            try:
                expr_root(e,self.p);s=expr_str(e)
                try:self._text=C.string_at(s).decode()
                finally:free(s)
            finally:expr_clear(e,1)
        return self._text
    def __float__(self):
        if self._float is None:
            b=ball_alloc(1)
            try:
                get_ball(b,self.p,128);s=ball_str(b,18,0)
                try:text=C.string_at(s).decode()
                finally:free(s)
            finally:ball_clear(b,1)
            self._float=float(re.search(r'[-+]?\d+(?:\.\d*)?(?:e[-+]?\d+)?',text).group())
        return self._float
    def __repr__(self):return self.text()

def arb_of(x, prec=None):
    """Contain a real algebraic number in a python-flint ball.

    Transfer the ball with an explicit enclosing radius, never by midpoint.
    """
    if not isinstance(x,A):
        x = A(x)
    bits = int(prec or flint.ctx.prec)
    b = ball_alloc(1)
    try:
        get_ball(b, x.p, bits)
        s = ball_str(b, (bits*30103)//100000 + 8, 0)
        try:
            with flint.ctx.workprec(bits):
                return flint.arb(C.string_at(s).decode('ascii'))
        finally:
            free(s)
    finally:
        ball_clear(b,1)

@lru_cache(None)
def cosine(p,q):
    out=A();cos_pi(out.p,p,q);return out
@lru_cache(None)
def sine(p,q):
    out=A();sin_pi(out.p,p,q);return out
@lru_cache(None)
def chord(n,k):
    k=min(k%n,(-k)%n)
    if k==0:return A(0)
    if k==1:return A(1)
    return (1-cosine(2*k,n))/(1-cosine(2,n))

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def scale(a,b):return tuple(x*b for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def norm(a):return dot(a,a)
def det(a,b,c):return dot(a,cross(b,c))

def solve(matrix,rhs):
    n=len(rhs);rows=[list(row)+[b] for row,b in zip(matrix,rhs)]
    for j in range(n):
        pivot=next((i for i in range(j,n) if rows[i][j]),None)
        if pivot is None:raise ZeroDivisionError('singular matrix')
        rows[j],rows[pivot]=rows[pivot],rows[j];v=rows[j][j];rows[j]=[x/v for x in rows[j]]
        for i in range(n):
            if i!=j:
                v=rows[i][j]
                if v:rows[i]=[x-v*y for x,y in zip(rows[i],rows[j])]
    return [r[-1] for r in rows]

if __name__=='__main__':
    a=A(2).sqrt();print(a,a*a,float(a));assert a*a==2
    c=cosine(2,7);assert 8*c*c*c+4*c*c-4*c-1==0
    print(c, float(c),chord(5,2));assert chord(5,2)==(A(3)+A(5).sqrt())/2
