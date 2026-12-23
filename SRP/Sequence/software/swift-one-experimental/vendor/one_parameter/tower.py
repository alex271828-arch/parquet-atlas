"""Sparse quadratic algebra over K(t), including reducible extensions.

Norm-zero division is UNSUPPORTED, never silently inverted. Every denominator
norm is retained as an exceptional parameter polynomial before cancellation.
"""
from time import monotonic

class Limit(Exception):pass
class Singular(Exception):pass

class Tower:
    def __init__(self,F,t,deadline,max_degree=768,max_terms=256,*,max_roots=8):
        self.F=F;self.t=t;self.relations=[];self.poles={};self.deadline=deadline
        self.max_degree=max_degree;self.max_terms=max_terms;self.max_roots=max_roots;self.operations=0
    def check(self,q=None):
        self.operations+=1
        if monotonic()>self.deadline:raise Limit('symbolic time allowance')
        if q is not None and self.max_degree is not None and max(q.numer.degree(),q.denom.degree())>self.max_degree:raise Limit('polynomial degree allowance')
    def element(self,c=0):return Element(self,{0:self.F(c)} if c else {})
    def root(self,r):
        if self.max_roots is not None and len(self.relations)>=self.max_roots:raise Limit('quadratic degree allowance')
        k=len(self.relations);self.relations.append(r)
        return Element(self,{1<<k:self.F.one})
    def pole(self,q):
        if q and q.numer.degree()>0:
            key=str(q.numer);self.poles[key]=q.numer
    def norm(self,x):
        while any(x.c.keys()):
            k=max(x.c).bit_length()-1;a,b=x.split(k);x=a*a-self.relations[k]*b*b
        return x.c.get(0,self.F.zero)

class Element:
    def __init__(self,T,c):
        self.T=T;self.c={m:v for m,v in c.items()if v}
        if T.max_terms is not None and len(self.c)>T.max_terms:raise Limit('quadratic coefficient allowance')
        for v in self.c.values():T.check(v)
    def coerce(self,o):return o if isinstance(o,Element)else self.T.element(o)
    def __bool__(self):return bool(self.c)
    def __neg__(self):return Element(self.T,{m:-v for m,v in self.c.items()})
    def __add__(self,o):
        o=self.coerce(o);d=dict(self.c)
        for m,v in o.c.items():d[m]=d.get(m,self.T.F.zero)+v
        return Element(self.T,d)
    __radd__=__add__
    def __sub__(self,o):return self+-self.coerce(o)
    def __rsub__(self,o):return self.coerce(o)+-self
    def __mul__(self,o):
        o=self.coerce(o);T=self.T;out={};queue=[]
        for a,x in self.c.items():
            for b,y in o.c.items():queue.append((a^b,a&b,x*y))
        while queue:
            T.check();mask,repeats,c=queue.pop()
            if not c:continue
            if not repeats:out[mask]=out.get(mask,T.F.zero)+c;continue
            k=(repeats&-repeats).bit_length()-1;rest=repeats^(1<<k)
            for m,v in T.relations[k].c.items():queue.append((mask^m,rest|(mask&m),c*v))
        return Element(T,out)
    __rmul__=__mul__
    def split(self,k):
        a={};b={};bit=1<<k
        for m,v in self.c.items():(b if m&bit else a)[m^bit if m&bit else m]=v
        return Element(self.T,a),Element(self.T,b)
    def inverse(self):
        # Only the event projection subclass tracks forbidden components.
        if hasattr(self.T,'guarded_inverse'):return self.T.guarded_inverse(self)
        T=self.T;q=self;factor=T.element(1)
        while any(q.c.keys()):
            k=max(q.c).bit_length()-1;a,b=q.split(k);conj=a-Element(T,{1<<k:T.F.one})*b
            factor=factor*conj;q=a*a-T.relations[k]*b*b
        value=q.c.get(0,T.F.zero)
        if not value:raise Singular('zero norm denominator: unresolved algebraic component')
        T.pole(value);return Element(T,{m:c/value for m,c in factor.c.items()})
    def __truediv__(self,o):return self*self.coerce(o).inverse()
    def __rtruediv__(self,o):return self.coerce(o)*self.inverse()
    def __pow__(self,n):
        if n<0:return self.inverse()**(-n)
        q=self.T.element(1);a=self
        while n:
            if n&1:q=q*a
            a=a*a;n//=2
        return q
