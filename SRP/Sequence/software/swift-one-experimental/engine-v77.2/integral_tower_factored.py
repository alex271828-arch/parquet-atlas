"""Integral quadratic polynomials with factored per-coordinate denominators.

Extension of integral_tower using a squarefree coprime denominator basis
refined by exact gcds of the imported denominators. No irreducible factorization
is required. Multiplication adds exponent vectors and addition takes their
coordinatewise maximum. Original scale/common-denominator poles are retained.
"""
from denominator_basis import build as denominator_basis
from sympy.polys.domains import QQ
from integral_tower import IntegralTower as BaseTower
from one_parameter.tower import Element as OldElement,Singular


class IntegralTower(BaseTower):
    def __init__(self,old,points,deadline):
        super().__init__(old,points,deadline)
        # Pairwise-coprime squarefree factors suffice for exponent vectors.
        # Refine only by denominators actually present; retain original D/poles.
        denominators=[self.lcm_denominators(c/self.scale_mask(mask)for mask,c in e.c.items())
                      for point in points.values()for e in point]
        self.denfactors=denominator_basis(self.F,self.D,denominators,self.check)
        self.denpolys=[self.from_fraction_polynomial(q)for q in self.denfactors]
        self.zerovector=(0,)*len(self.denfactors);self.denpowers={self.zerovector:self.one};self.fraction_denpowers={self.zerovector:self.F.one}
        self.points={}
        for v,point in points.items():
            xyz=[]
            for e in point:
                coefficients={mask:c/self.scale_mask(mask)for mask,c in e.c.items()}
                d=self.lcm_denominators(coefficients.values());powers=[];remaining=d
                for factor in self.denfactors:
                    multiplicity=0
                    while remaining.numer.degree()>=factor.numer.degree():
                        quotient=remaining/factor
                        if quotient.denom.degree()>0:break
                        remaining=quotient;multiplicity+=1
                    powers.append(multiplicity)
                if remaining!=self.F.one:raise ArithmeticError('Uncovered initial denominator factor or leading coefficient')
                p=self.zero
                for mask,c in coefficients.items():p+=self.from_fraction_polynomial(c*d)*self.monomial(mask)
                xyz.append(IntegralElement(self,self.reduce(p),tuple(powers)))
            self.points[v]=tuple(xyz)
    def vector(self,e):return self.zerovector if e==0 else e
    def denpower(self,e):
        e=self.vector(e)
        if e not in self.denpowers:
            p=self.one
            for g,n in zip(self.denpolys,e):
                if n:p*=g**n
            self.denpowers[e]=self.reduce(p)
        return self.denpowers[e]
    def fraction_denpower(self,e):
        e=self.vector(e)
        if e not in self.fraction_denpowers:
            q=self.F.one
            for g,n in zip(self.denfactors,e):
                if n:q=q*g**n
            self.fraction_denpowers[e]=q
        return self.fraction_denpowers[e]
    def element(self,c=0):
        q=self.F(c)
        if q.denom.degree()>0:raise Singular('Variable denominator requires a separately recorded chart')
        return IntegralElement(self,self.from_fraction_polynomial(q),0)
    def coerce(self,x):
        if isinstance(x,IntegralElement):
            if x.T is not self:raise ValueError('Different integral towers')
            return x
        return self.element(x)
    def norm(self,x):
        x=self.coerce(x)
        for j in reversed(range(self.count)):
            i=self.count-1-j
            if x.p.degrees()[i]>0:
                x=x*IntegralElement(self,self.R.from_dict({m:(-c if m[i]&1 else c)for m,c in x.p.terms()}),x.exponent)
        if any(x.p.degrees()[i]>0 for i in range(self.count)):raise ArithmeticError('Norm did not eliminate every generator')
        return x
    def export(self,x):
        x=self.coerce(x);parts={}
        for m,c in x.p.terms():
            mask=sum(int(bool(m[self.count-1-j]))<<j for j in range(self.count));power=int(m[-1]);a=int(m[self.count])
            parts.setdefault(mask,{}).setdefault(power,[QQ.zero]*(1 if self.K.is_QQ else self.K.mod.degree()))[a]+=QQ(str(c))
        coefficients={}
        for mask,terms in parts.items():
            rows={}
            for power,cs in terms.items():rows[(power,)]=cs[0]if self.K.is_QQ else self.K.dtype(cs[::-1],self.K.mod.to_list(),self.K.dom)
            q=self.F(self.F.ring.from_dict(rows))*self.scale_mask(mask)/self.fraction_denpower(x.exponent)
            if q:coefficients[mask]=q
        return OldElement(self.old,coefficients)


class IntegralElement:
    def __init__(self,T,p,exponent):
        self.T=T;self.p=p;self.exponent=T.vector(exponent)if p else T.zerovector;T.check()
    def __bool__(self):return bool(self.p)
    def __neg__(self):return IntegralElement(self.T,-self.p,self.exponent)
    def __add__(self,o):
        T=self.T;o=T.coerce(o);e=tuple(map(max,zip(self.exponent,o.exponent)))
        a=tuple(x-y for x,y in zip(e,self.exponent));b=tuple(x-y for x,y in zip(e,o.exponent))
        return IntegralElement(T,T.reduce(self.p*T.denpower(a)+o.p*T.denpower(b)),e)
    __radd__=__add__
    def __sub__(self,o):return self+-self.T.coerce(o)
    def __rsub__(self,o):return self.T.coerce(o)+-self
    def __mul__(self,o):
        T=self.T;o=T.coerce(o)
        return IntegralElement(T,T.reduce(self.p*o.p),tuple(x+y for x,y in zip(self.exponent,o.exponent)))
    __rmul__=__mul__
    def __truediv__(self,o):
        T=self.T;o=T.coerce(o)
        if any(o.exponent)or any(o.p.degrees()[i]>0 for i in range(T.count))or o.p.degrees()[-1]>0:raise Singular('Integral experimental arithmetic only divides by exact constants')
        if not o:raise Singular('Zero constant denominator')
        return self*T.element(1/T.export(o).c.get(0,T.F.zero))
    def __pow__(self,n):
        if n<0:raise Singular('Negative power requires separately recorded denominator')
        value=self.T.element(1);base=self
        while n:
            if n&1:value=value*base
            n//=2
            if n:base=base*base
        return value
