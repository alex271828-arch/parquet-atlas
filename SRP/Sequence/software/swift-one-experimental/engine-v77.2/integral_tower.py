"""Experimental polynomial arithmetic for a fixed quadratic construction.

Write each old generator r_j as h_j/s_j(t), choosing s_j so h_j^2 is
polynomial in preceding h's. A single common polynomial D clears all imported
point denominators. Operations use N/D^e and polynomial remainder arithmetic;
there are no rational-function gcds between import and explicit export. Every
s_j and D is retained as an exceptional factor. No division by a variable or
zero-norm algebraic element is implemented or silently assumed.
"""
from time import monotonic
from sympy.polys.domains import QQ
from flint import fmpq,fmpq_mpoly_ctx
from one_parameter.tower import Limit,Singular,Element as OldElement


class IntegralTower:
    def __init__(self,old,points,deadline):
        self.old=old;self.F=old.F;self.K=old.F.K;self.deadline=deadline
        self.count=len(old.relations);self.scales=[];self.relations=[];self.poles=[];self.operations=0
        names=['h'+str(k)for k in reversed(range(self.count))]+['_theta','t']
        self.R=fmpq_mpoly_ctx.get(names,ordering='lex');self.vars=self.R.gens();self.theta=self.vars[self.count];self.t=self.vars[-1]
        self.modulus=None if self.K.is_QQ else self.polynomial([(i,c)for i,c in enumerate(reversed(self.K.mod.to_list()))],coefficient_variable=True)
        self.one=self.R.constant(1);self.zero=self.R.constant(0)
        def scale_mask(mask):
            z=self.F.one
            for k,s in enumerate(self.scales):
                if mask&(1<<k):z=z*s
            return z
        self.scale_mask=scale_mask
        for j,relation in enumerate(old.relations):
            coeffs={mask:c/scale_mask(mask)for mask,c in relation.c.items()}
            s=self.lcm_denominators(coeffs.values());self.scales.append(s);self.poles.append(('generator_scale',j,self.from_fraction_polynomial(s)))
            polynomial=self.zero
            for mask,c in coeffs.items():
                coefficient=c*s*s
                if coefficient.denom.degree()!=0:raise ArithmeticError('Integral relation denominator was not cleared')
                polynomial+=self.from_fraction_polynomial(coefficient)*self.monomial(mask)
            self.relations.append(self.reduce(polynomial,upto=j))
        adjusted={v:tuple({mask:c/scale_mask(mask)for mask,c in e.c.items()}for e in point)for v,point in points.items()}
        self.D=self.lcm_denominators(c for point in adjusted.values()for e in point for c in e.values())
        self.denominator=self.from_fraction_polynomial(self.D);self.denpowers={0:self.one,1:self.denominator}
        self.poles.append(('common_denominator',None,self.denominator))
        self.points={}
        for v,point in adjusted.items():
            xyz=[]
            for coefficients in point:
                p=self.zero
                for mask,c in coefficients.items():
                    coefficient=c*self.D
                    if coefficient.denom.degree()!=0:raise ArithmeticError('Common point denominator was not cleared')
                    p+=self.from_fraction_polynomial(coefficient)*self.monomial(mask)
                xyz.append(IntegralElement(self,self.reduce(p),1))
            self.points[v]=tuple(xyz)
    def check(self):
        self.operations+=1
        if monotonic()>self.deadline:raise Limit('integral polynomial time allowance')
    def lcm_denominators(self,values):
        out=self.F.one
        for c in values:
            d=self.F(c.denom);ratio=d/out
            out=out*self.F(ratio.numer)
        return out
    def polynomial(self,rows,coefficient_variable=False):
        terms={}
        for power,c in rows:
            if coefficient_variable:
                exponent=[0]*(self.count+2);exponent[self.count]=power;terms[tuple(exponent)]=fmpq(str(c))
            else:
                coefficients=[c]if self.K.is_QQ else list(reversed(c.to_list()))
                for k,value in enumerate(coefficients):
                    if value:
                        exponent=[0]*(self.count+2);exponent[self.count]=k;exponent[-1]=power;terms[tuple(exponent)]=fmpq(str(value))
        return self.R.from_dict(terms)
    def from_fraction_polynomial(self,q):
        if q.denom.degree()!=0:raise ValueError('A polynomial coefficient is required')
        # Reduced native fractions have monic denominator, so degree zero is 1.
        return self.polynomial((m[0],c)for m,c in q.numer.items())
    def monomial(self,mask):
        exponent=[0]*(self.count+2)
        for k in range(self.count):exponent[self.count-1-k]=int(bool(mask&(1<<k)))
        return self.R.from_dict({tuple(exponent):fmpq(1)})
    def reduce(self,p,upto=None):
        self.check();upto=len(self.relations)if upto is None else upto
        for j in reversed(range(upto)):
            if p.degrees()[self.count-1-j]>=2:p=p%(self.vars[self.count-1-j]**2-self.relations[j])
        if self.modulus is not None:p=p%self.modulus
        return p
    def denpower(self,e):
        if e not in self.denpowers:self.denpowers[e]=self.denominator**e
        return self.denpowers[e]
    def element(self,c=0):
        q=self.F(c)
        if q.denom.degree()>0:raise Singular('Variable denominator requires a separately recorded chart')
        return IntegralElement(self,self.from_fraction_polynomial(q),0)
    def norm(self,x):
        x=self.coerce(x)
        for j in reversed(range(self.count)):
            i=self.count-1-j
            if x.p.degrees()[i]>0:
                terms={m:(-c if m[i]&1 else c)for m,c in x.p.terms()}
                x=x*IntegralElement(self,self.R.from_dict(terms),x.exponent)
        if any(x.p.degrees()[i]>0 for i in range(self.count)):raise ArithmeticError('Norm did not eliminate every generator')
        return x
    def pole(self,q):
        q=self.coerce(q)
        if q:self.poles.append(('local_gram',None,q.p))
    def coerce(self,x):
        if isinstance(x,IntegralElement):
            if x.T is not self:raise ValueError('Different integral towers')
            return x
        return self.element(x)
    def export(self,x):
        """Return an original Tower element; this is an explicit gcd boundary."""
        x=self.coerce(x);parts={}
        for m,c in x.p.terms():
            mask=sum(int(bool(m[self.count-1-j]))<<j for j in range(self.count));power=int(m[-1]);a=int(m[self.count])
            parts.setdefault(mask,{}).setdefault(power,[QQ.zero]*(1 if self.K.is_QQ else self.K.mod.degree()))[a]+=QQ(str(c))
        coefficients={}
        for mask,terms in parts.items():
            rows={}
            for power,cs in terms.items():rows[(power,)]=cs[0]if self.K.is_QQ else self.K.dtype(cs[::-1],self.K.mod.to_list(),self.K.dom)
            q=self.F(self.F.ring.from_dict(rows))*self.scale_mask(mask)/(self.D**x.exponent)
            if q:coefficients[mask]=q
        return OldElement(self.old,coefficients)


class IntegralElement:
    def __init__(self,T,p,exponent):
        self.T=T;self.p=p;self.exponent=exponent if p else 0;T.check()
    def __bool__(self):return bool(self.p)
    def __neg__(self):return IntegralElement(self.T,-self.p,self.exponent)
    def __add__(self,o):
        T=self.T;o=T.coerce(o);e=max(self.exponent,o.exponent)
        return IntegralElement(T,self.p*T.denpower(e-self.exponent)+o.p*T.denpower(e-o.exponent),e)
    __radd__=__add__
    def __sub__(self,o):return self+-self.T.coerce(o)
    def __rsub__(self,o):return self.T.coerce(o)+-self
    def __mul__(self,o):
        T=self.T;o=T.coerce(o)
        return IntegralElement(T,T.reduce(self.p*o.p),self.exponent+o.exponent)
    __rmul__=__mul__
    def __truediv__(self,o):
        T=self.T;o=T.coerce(o)
        if o.exponent or any(o.p.degrees()[i]>0 for i in range(T.count))or o.p.degrees()[-1]>0:
            raise Singular('Integral experimental arithmetic only divides by exact constants')
        if not o:raise Singular('Zero constant denominator')
        value=T.export(o).c.get(0,T.F.zero)
        return self*T.element(1/value)
    def __pow__(self,n):
        if n<0:raise Singular('Negative power requires separately recorded denominator')
        value=self.T.element(1);base=self
        while n:
            if n&1:value=value*base
            n//=2
            if n:base=base*base
        return value
