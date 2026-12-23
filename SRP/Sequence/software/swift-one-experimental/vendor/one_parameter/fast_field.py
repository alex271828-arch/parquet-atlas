"""FLINT-backed K(t), with a SymPy-compatible data-only coefficient interface.

The small C adapter owns every native object. Python never assumes C layouts.
Unavailable native dependencies leave the reference arithmetic usable.
"""
import ctypes as C
import os,subprocess,tempfile,sys,platform,shutil,json
from hashlib import sha256
from pathlib import Path
from sympy.polys.domains import QQ

_LIB=None
def library():
 global _LIB
 if _LIB is not None:return _LIB
 source=Path(__file__).with_name('field_native.c')
 base=Path('/opt/homebrew') if Path('/opt/homebrew/include/flint/gr.h').exists() else Path('/usr')
 # FLINT structs are compiled into the opaque adapter. A cached binary must
 # therefore follow header/ABI updates, not just changes to our adapter source.
 h=sha256(source.read_bytes())
 h.update(json.dumps([sys.platform,platform.machine(),platform.architecture()[0],platform.release()]).encode())
 for header in sorted((base/'include/flint').glob('*.h')):
  h.update(header.name.encode()+b'\0'+header.read_bytes())
 dependencies=list((base/'lib').glob('libflint*'))+list((base/'lib').glob('*/libflint*'))
 compiler=shutil.which('cc')
 if compiler:dependencies.append(Path(compiler))
 for dep in sorted(set(p.resolve() for p in dependencies if p.is_file())):
  stat=dep.stat();h.update(json.dumps([str(dep),stat.st_size,stat.st_mtime_ns]).encode())
 tag=h.hexdigest()[:24]
 directory=Path(tempfile.gettempdir())/('srp-general-field-'+str(os.getuid()));directory.mkdir(exist_ok=True)
 target=directory/(tag+('.dylib' if sys.platform=='darwin' else '.so'))
 if not target.exists():
  pending=target.with_name(target.name+f'.{os.getpid()}.tmp')
  try:
   subprocess.run(['cc','-O2','-dynamiclib' if sys.platform=='darwin' else '-shared','-fPIC','-I'+str(base/'include'),str(source),'-L'+str(base/'lib'),'-lflint','-o',str(pending)],check=True,capture_output=True,timeout=15)
   pending.replace(target)
  finally:
   pending.unlink(missing_ok=True)
 lib=C.CDLL(str(target));p=C.c_void_p
 for name,args,result in [('field',[C.c_char_p],p),('field_free',[p],None),('new',[p],p),('free',[p],None),('degree',[p,C.c_int],C.c_long),('set',[p,C.c_int,C.c_long,C.c_char_p],C.c_int),('coefficient',[p,C.c_int,C.c_long],p),('string_free',[p],None),('normalize',[p],C.c_int),('binary',[p,p,C.c_int],p),('neg',[p],p),('equal',[p,p],C.c_int)]:
  f=getattr(lib,'op_'+name);f.argtypes=args;f.restype=result
 _LIB=lib;return lib

class Field:
 def __init__(self,K):
  self.K=K;self.lib=library();cs=[QQ(0),QQ(1)] if K.is_QQ else list(reversed(K.mod.to_list()))
  self.ptr=self.lib.op_field(','.join(map(str,cs)).encode())
  if not self.ptr:raise ArithmeticError('native field initialization failed')
  self.ring=self
 @property
 def zero(self):return self(0)
 @property
 def one(self):return self(1)
 def __del__(self):
  if getattr(self,'ptr',None):self.lib.op_field_free(self.ptr);self.ptr=None
 def coefficient_text(self,c):
  c=self.K.convert(c);cs=[c] if self.K.is_QQ else list(reversed(c.to_list()))
  return ','.join(map(str,cs or [0])).encode()
 def __call__(self,c):
  if isinstance(c,Fraction):
   if c.F is not self:raise ValueError('different rational function fields')
   return c
  if isinstance(c,Polynomial):return self.new(c,None)
  q=Fraction(self,self.lib.op_new(self.ptr));self.set(q,False,0,c);return q
 def set(self,q,den,i,c):
  if self.lib.op_set(q.ptr,den,i,self.coefficient_text(c)):raise ArithmeticError('native coefficient conversion failed')
 def from_dict(self,d):
  q=self(0)
  for (i,),c in d.items():self.set(q,False,i,c)
  return q.numer
 def new(self,n,d):
  q=self(0)
  for (i,),c in n.items():self.set(q,False,i,c)
  if d is not None:
   self.set(q,True,0,0)
   for (i,),c in d.items():self.set(q,True,i,c)
  if self.lib.op_normalize(q.ptr):raise ArithmeticError('native rational function normalization failed')
  return q

class Polynomial:
 def __init__(self,q,den):self.q=q;self.den=den
 def degree(self):return self.q.F.lib.op_degree(self.q.ptr,self.den)
 def items(self):
  F=self.q.F
  for i in range(self.degree()+1):
   p=F.lib.op_coefficient(self.q.ptr,self.den,i)
   if not p:raise ArithmeticError('native coefficient extraction failed')
   try:cs=[QQ(v) for v in C.string_at(p).decode().split(',')]
   finally:F.lib.op_string_free(p)
   c=cs[0] if F.K.is_QQ else F.K.dtype(cs[::-1],F.K.mod.to_list(),F.K.dom)
   if c:yield (i,),c
 def __bool__(self):return self.degree()>=0
 def __str__(self):return str([(m,[str(v) for v in (c.to_list() if not self.q.F.K.is_QQ else [c])])for m,c in self.items()])

class Fraction:
 def __init__(self,F,ptr):
  if not ptr:raise ArithmeticError('native field operation failed')
  self.F=F;self.ptr=ptr
 def __del__(self):
  if getattr(self,'ptr',None):self.F.lib.op_free(self.ptr);self.ptr=None
 @property
 def numer(self):return Polynomial(self,False)
 @property
 def denom(self):return Polynomial(self,True)
 def __bool__(self):return self.numer.degree()>=0
 def operation(self,o,kind):
  o=self.F(o);return Fraction(self.F,self.F.lib.op_binary(self.ptr,o.ptr,kind))
 def __add__(self,o):return self.operation(o,0)
 __radd__=__add__
 def __sub__(self,o):return self.operation(o,1)
 def __rsub__(self,o):return self.F(o)-self
 def __mul__(self,o):return self.operation(o,2)
 __rmul__=__mul__
 def __truediv__(self,o):return self.operation(o,3)
 def __rtruediv__(self,o):return self.F(o)/self
 def __neg__(self):return Fraction(self.F,self.F.lib.op_neg(self.ptr))
 def __eq__(self,o):
  o=self.F(o);return bool(self.F.lib.op_equal(self.ptr,o.ptr))
 def __pow__(self,n):
  if n<0:return (self.F.one/self)**(-n)
  q=self.F.one;a=self
  while n:
   if n&1:q=q*a
   n//=2
   if n:a=a*a
  return q
 def __str__(self):return '('+str(self.numer)+')/('+str(self.denom)+')'

def field(K):
 F=Field(K);t=F(0);F.set(t,False,1,1);return F,t
