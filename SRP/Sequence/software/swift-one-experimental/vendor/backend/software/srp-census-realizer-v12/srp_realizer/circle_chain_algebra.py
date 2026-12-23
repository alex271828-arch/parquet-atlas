"""Exhaustive circle-chain closure reduction over exact algebraic fields.

Four unit equilateral tips on a verified equal-step circular arc are joined by
unit edges and a regular square or pentagon closure. Their half-angle parameters satisfy
a symmetric biquadratic. Projective Vieta propagation gives four exhaustive
walks. A bordered Gram determinant supplies an exact necessary closure.

The optional fifth tip and its prescribed next-face chord are tested in each
irreducible closure residue field. No root coordinates, approximate decisions,
input identifiers, or stored eliminants are used. Exceptional parameter fibres
are enumerated before any denominator saturation. The only successful result
asserts that every feasible placement has one common tip-circle parameter;
constructing its radial and height branches belongs to the caller.
"""
from functools import lru_cache
from itertools import product
import copy
import time
from math import comb, gcd

import sympy as S

from .arithmetic import Undecided, nonzero_sign, encode_scalar
from .ordered_roots import OrderedRootIsolator


class _Unsupported(Exception):
    pass


# Optional-strategy allowances, never mathematical exclusions. The outer
# worker also bounds wall time; these guards avoid starting oversized work.
_MAX_SCALAR_NODES=512
_MAX_EXPANDED_TERMS=4096
_MAX_COEFFICIENT_BITS=8192
_MAX_POLYNOMIAL_DEGREE=512
_MAX_NORM_DEGREE=2048


def _scalar_preflight(values, maximum_degree=16):
    seen=set();radicals=set();terms={};degree=1
    stack=[(S.sympify(x),False) for x in values if x is not None]
    while stack:
        value,ready=stack.pop()
        if value in terms:continue
        if not ready:
            if value not in seen:
                seen.add(value)
                if len(seen)>_MAX_SCALAR_NODES:raise _Unsupported('Optional scalar DAG allowance exceeded')
            if value.is_Rational:
                if max(abs(int(value.p)).bit_length(),int(value.q).bit_length())>_MAX_COEFFICIENT_BITS:
                    raise _Unsupported('Optional scalar coefficient allowance exceeded')
                terms[value]=1;continue
            if isinstance(value,S.CRootOf):
                degree*=value.poly.degree()
                if degree>maximum_degree:raise _Unsupported('Optional coefficient degree preflight exceeded')
                terms[value]=1;continue
            if not (value.is_Add or value.is_Mul or (value.is_Pow and value.exp.is_Rational)):
                raise _Unsupported('Scalar form outside optional radical/isolated-root chart')
            if value.is_Pow:
                exponent=value.exp
                if abs(int(exponent.p))>64 or int(exponent.q)>16:
                    raise _Unsupported('Optional scalar power allowance exceeded')
                if not exponent.is_Integer:
                    atom=(value.base,int(exponent.q))
                    if atom not in radicals:
                        radicals.add(atom);degree*=int(exponent.q)
                        if degree>maximum_degree:raise _Unsupported('Optional coefficient degree preflight exceeded')
            stack.append((value,True));stack.extend((x,False) for x in value.args)
        else:
            if value.is_Add:bound=sum(terms[x] for x in value.args)
            elif value.is_Mul:
                bound=1
                for x in value.args:
                    bound*=terms[x]
                    if bound>_MAX_EXPANDED_TERMS:break
            elif value.exp.is_Integer and value.exp>0:
                bound=comb(terms[value.base]+int(value.exp)-1,int(value.exp))
            else:bound=1
            if bound>_MAX_EXPANDED_TERMS:raise _Unsupported('Optional scalar expansion preflight exceeded')
            terms[value]=bound
    return dict(nodes=len(seen),degree_upper_bound=degree)


def _poly_preflight(polynomial,stage,degree_bound=None):
    if polynomial.is_zero:return
    degree=int(polynomial.total_degree()) if degree_bound is None else int(degree_bound)
    field_degree=polynomial.domain.mod.degree() if polynomial.domain.is_AlgebraicField else 1
    if degree>_MAX_POLYNOMIAL_DEGREE or degree*field_degree>_MAX_NORM_DEGREE:
        raise _Unsupported('Optional '+stage+' degree preflight exceeded')
    data=polynomial.rep.to_dict()
    if len(data)>_MAX_EXPANDED_TERMS:raise _Unsupported('Optional '+stage+' term allowance exceeded')
    for value in data.values():
        coefficients=value.to_list() if hasattr(value,'to_list') else [value]
        for coefficient in coefficients:
            if max(abs(int(coefficient.numerator)).bit_length(),int(coefficient.denominator).bit_length())>_MAX_COEFFICIENT_BITS:
                raise _Unsupported('Optional '+stage+' coefficient allowance exceeded')


def _resultant_preflight(left,right,stage):
    # Both polynomials use the eliminated variable first. This bounds the
    # degree of their resultant in the remaining variable before computing it.
    _poly_preflight(left,stage);_poly_preflight(right,stage)
    bound=int(left.degree(0))*int(right.degree(1))+int(right.degree(0))*int(left.degree(1))
    _poly_preflight(left,stage,degree_bound=bound)


def _gram_polynomial(lam,field):
    X,Y,Z,L=S.symbols('X Y Z L')
    rhs=S.Matrix([S.Rational(1,2),-L/2,S.Rational(1,2)-L*Y])
    gram=S.Matrix([[1,X,Z],[X,1,Y],[Z,Y,1]])
    return S.Poly(gram.row_join(rhs).col_join(S.Matrix([[*rhs,1]])).det().subs(L,lam),X,Y,Z,domain=field)


def _sign(field, value):
    if value == field.zero:
        return 0
    return nonzero_sign(field.to_sympy(value))


def _metric_data(cosine, apothem2, chord2, closure_size=5):
    _scalar_preflight((cosine,apothem2,chord2))
    if apothem2==0 or apothem2.is_negative is True:
        raise _Unsupported('Degenerate circle apothem')
    if apothem2.is_positive is not True:
        original=S.QQ.algebraic_field(apothem2)
        if _sign(original,original.from_sympy(apothem2))<=0:
            raise _Unsupported('Degenerate circle apothem')
    r2=S.Rational(3,4)
    hr=S.sqrt(3*apothem2)/2
    lam=S.simplify(2*S.cos(2*S.pi/closure_size))
    A=S.expand((cosine-1)*(apothem2+r2-2*hr)+S.Rational(1,2))
    B=S.expand((cosine-1)*apothem2-(cosine+1)*r2+S.Rational(1,2))
    C=S.expand((cosine-1)*(apothem2+r2+2*hr)+S.Rational(1,2))
    _scalar_preflight((cosine,apothem2,chord2,hr,lam))
    # Prefer a small natural generator when it already contains all data.
    values=[A,B,C,apothem2,hr,r2,cosine,lam]
    if chord2 is not None:
        values.append(chord2)
    try:
        field=S.QQ.algebraic_field(hr)
        for value in values:field.from_sympy(value)
    except (ValueError,TypeError,S.polys.polyerrors.CoercionFailed):
        field=S.QQ.algebraic_field(*values)
    if field.mod.degree()>16:
        raise _Unsupported('Optional circle-chain coefficient degree exceeded')
    cv=field.from_sympy
    if (_sign(field,cv(1-cosine))<=0 or _sign(field,cv(1+cosine))<=0
            or _sign(field,cv(apothem2))<=0):
        raise _Unsupported('Degenerate circle metric')
    if cv(2*(1-cosine)*(apothem2+S.Rational(1,4))-1) != field.zero:
        raise _Unsupported('Circle metric does not have unit adjacent anchor chords')
    if cv(A)==field.zero or cv(B)==field.zero:
        raise _Unsupported('Degenerate projective biquadratic coefficient')
    return field,A,B,C,apothem2,hr,r2,cosine,lam,chord2


def _determinant(matrix, zero, one):
    result=one
    matrix=[list(row) for row in matrix]
    for col in range(len(matrix)):
        pivot=next((i for i in range(col,len(matrix)) if matrix[i][col]!=zero),None)
        if pivot is None:return zero
        if pivot!=col:
            matrix[pivot],matrix[col]=matrix[col],matrix[pivot]
            result=-result
        value=matrix[col][col]
        result*=value
        for i in range(col+1,len(matrix)):
            ratio=matrix[i][col]/value
            for j in range(col+1,len(matrix)):
                matrix[i][j]-=ratio*matrix[col][j]
    return result


def _exceptional_fibres(metrics):
    """Every pole projection, both initial neighbours, and every subsequent walk.

    A quadratic resultant saturation can remove the other v branch at the
    same u. Therefore the entire projected fibre is retained here. Successful
    return proves the original closure nonzero at every such configuration.
    """
    K,A0,B0,C0,h20,hr0,r20,cosine0,lam0,_=metrics
    cv=K.from_sympy
    ratio=-cv(B0)/cv(A0)
    if _sign(K,ratio)<=0:
        # No real neighbour of infinity; subsequent denominator projections
        # are still independently checked by ordered Sturm isolation below.
        return S.Poly(1,S.Symbol('u'),domain=K),dict(configurations=0,projected_values=0)
    neighbour=S.sqrt(K.to_sympy(ratio))
    _scalar_preflight((K.ext.as_expr(),neighbour),maximum_degree=32)
    field=S.QQ.algebraic_field(K.ext.as_expr(),neighbour)
    if field.mod.degree()>32:
        raise _Unsupported('Optional projective pole extension degree exceeded')
    cv=field.from_sympy
    A,B,C,h2,hr,r2,cosine,lam=map(cv,(A0,B0,C0,h20,hr0,r20,cosine0,lam0))
    z,o=field.zero,field.one
    s=cv(neighbour)
    if A*s*s+B != z:raise _Unsupported('Pole neighbour identity failed')
    cosines={0:o,1:cosine}
    for i in range(2,4):cosines[i]=2*cosine*cosines[i-1]-cosines[i-2]

    def canonical(p,t):
        if p==z and t==z:raise _Unsupported('Continuous or undefined projective fibre')
        return (p/t,o) if t!=z else (o,z)
    def partner(previous,current):
        p,t=previous;r,d=current
        a,b,c=A*r*r+B*d*d,3*r*d,B*r*r+C*d*d
        if a*p*p+b*p*t+c*t*t != z:raise _Unsupported('Projective edge identity failed')
        if t!=z:return canonical(-b*t-a*p,a*t)
        if a!=z:raise _Unsupported('Unexpected projective leading coefficient')
        return canonical(-c,b)
    def circle(pair):
        p,t=pair;den=p*p+t*t
        if den==z:raise _Unsupported('Nonreal circle parameter')
        return (t*t-p*p)/den,2*p*t/den
    def distance(first,second,separation):
        c1,s1=circle(first);c2,s2=circle(second);k=cosines[separation]
        return 2*h2*(o-k)+2*hr*(o-k)*(c1+c2)+2*r2*(o-k*c1*c2-s1*s2)
    def closure(tips):
        d02=distance(tips[0],tips[2],2);d13=distance(tips[1],tips[3],2);d03=distance(tips[0],tips[3],3)
        X,Y,Z=o-d02/2,(d13-2)/2,(d02+d13-d03-o)/2
        rhs=[o/2,-lam/2,o/2-lam*Y]
        gram=[[o,X,Z],[X,o,Y],[Z,Y,o]]
        return _determinant([row+[rhs[i]] for i,row in enumerate(gram)]+[rhs+[o]],z,o)
    poles=set()
    for edge,side,sign in product(range(3),range(2),(-1,1)):
        seed=[(o,z),(sign*s,o)]
        if side:seed.reverse()
        bank=[(edge,seed)]
        while bank:
            first,chain=bank.pop()
            if first>0:
                for option in {chain[1],partner(chain[1],chain[0])}:bank.append((first-1,[option]+chain))
            elif len(chain)<4:
                for option in {chain[-2],partner(chain[-2],chain[-1])}:bank.append((first,chain+[option]))
            else:poles.add(tuple(chain))
    projected={chain[0]:chain[1] for chain in poles}
    configurations=set()
    for first,known in projected.items():
        bank=[[first,second] for second in {known,partner(known,first)}]
        while bank:
            chain=bank.pop()
            if len(chain)<4:
                for option in {chain[-2],partner(chain[-2],chain[-1])}:bank.append(chain+[option])
            else:configurations.add(tuple(chain))
    for chain in configurations:
        if any(distance(chain[i],chain[i+1],1)!=o for i in range(3)):
            raise _Unsupported('Exceptional unit-distance identity failed')
        if closure(chain)==z:
            raise _Unsupported('An exceptional projective fibre satisfies the closure')
    u=S.Symbol('u');cutset=S.Poly(1,u,domain=field)
    for p,t in projected:
        if t!=z:cutset*=S.Poly.from_list([o,-p],u,domain=field)
    # Every sign-conjugate pole is included, so the projected polynomial should
    # descend to the original field. Refuse rather than assume that descent.
    cutset=S.Poly.from_list([K.from_sympy(field.to_sympy(c)) for c in cutset.rep.to_list()],u,domain=K)
    return cutset,dict(configurations=len(configurations),actual_pole_chains=len(poles),
                       projected_values=len(projected),closure_candidates=0,
                       method='Exact projective Vieta propagation; original bordered Gram closure')


def _strip_supported_projection(polynomial,cutset):
    """Prove a saturated projection has no unexamined real initial parameter."""
    if polynomial.is_zero:raise _Unsupported('Identically vanishing denominator projection')
    _poly_preflight(polynomial,'denominator projection')
    remaining=polynomial.sqf_part()
    common=remaining.gcd(cutset)
    if common.degree()>0:remaining=remaining.exquo(common)
    if remaining.degree()>0:
        roots=OrderedRootIsolator(remaining).isolate()
        if roots['real_roots']:
            raise _Unsupported('A denominator projection has an unexamined real fibre')


def _linear_common(polynomials):
    """GCD in K[u,v] for rows of v-degree at most one (Gauss's lemma)."""
    first=next(p for p in polynomials if p)
    u,v=first.gens; field=first.domain
    def row(p):
        terms=p.rep.to_dict()
        return [S.Poly.from_dict({(i,):c for (i,j),c in terms.items() if j==k},u,domain=field)
                for k in (0,1)]
    def embed(p):
        return S.Poly.from_dict({(i,0):c for (i,),c in p.rep.to_dict().items()},u,v,domain=field)
    if any(p and p.degree(v)>1 for p in polynomials):
        common = first
        for p in polynomials:
            common = common.gcd(p)
        return common.monic()
    rows=[row(p) for p in polynomials if p]
    a,b=rows[0]
    initial_content=a.gcd(b)
    content=initial_content
    for c,d in rows[1:]:
        if content.degree()==0:break
        content=content.gcd(c).gcd(d)
    common=embed(content)
    if b and all(d and a*d==b*c for c,d in rows[1:]):
        common*=first.exquo(embed(initial_content))
    return common.monic()


def _univariate_gcd(first,second):
    """Remove monomial powers, then use a smaller variable when possible."""
    if not first or not second:return first.gcd(second)
    terms=[p.rep.to_dict() for p in (first,second)]
    floors=[min(i for i, in t) for t in terms]
    stride=0
    for t,low in zip(terms,floors):
        for i, in t:stride=gcd(stride,i-low)
    if stride<=1:return first.gcd(second)
    u,=first.gens; field=first.domain
    left,right=[S.Poly.from_dict({((i-low)//stride,):c for (i,),c in t.items()},u,domain=field)
                for t,low in zip(terms,floors)]
    reduced=left.gcd(right)
    # Coprime cofactors stay coprime under substitution by their Bezout identity.
    return S.Poly.from_dict({(i*stride+min(floors),):c for (i,),c in reduced.rep.to_dict().items()},
                            u,domain=field)


def _projective_eliminants(metrics,cutset,report):
    K,A0,B0,C0,h20,hr0,r20,cosine0,lam0,_=metrics
    u,v=S.symbols('u v')
    def P(value):return S.Poly(value,u,v,domain=K)
    A,B,C=map(P,(A0,B0,C0));one,zero=P(1),P(0)
    F=A*P(u*u*v*v)+B*P(u*u+v*v)+P(3*u*v)+C
    if not F.is_irreducible:
        raise _Unsupported('Reducible initial biquadratic needs separate components')
    fp=F.reorder(v,u);T=P(A0*u*u+B0)
    cosines={0:one,1:P(cosine0)}
    for i in range(2,4):cosines[i]=2*P(cosine0)*cosines[i-1]-cosines[i-2]
    h2,hr,r2=map(P,(h20,hr0,r20))
    H=_gram_polynomial(lam0,K)
    gram_degree=int(H.total_degree())
    for walk in product((0,1),repeat=2):
        cancelled=[]
        def normalize(polynomials):
            for p in polynomials:
                predicted=int(p.degree(u))+2*max(0,int(p.degree(v))-1) if p else 0
                _poly_preflight(p,'projective normalization',degree_bound=predicted)
            exponents=[max(0,int(p.degree(v))-1) if p else 0 for p in polynomials]
            power=max(exponents)
            answer=[p.reorder(v,u).prem(fp).reorder(u,v)*T**(power-e) if e else p*T**power
                    for p,e in zip(polynomials,exponents)]
            common=_linear_common(answer) if any(answer) else one
            if common.total_degree()>0:
                cancelled.append(common)
                answer=[p.exquo(common) for p in answer]
            return answer
        def partner(previous,current):
            p,t=previous;r,d=current;a=A*r*r+B*d*d;b=3*r*d
            return normalize([-b*t-a*p,a*t])
        def circle(pair):
            p,t=pair;return normalize([t*t-p*p,2*p*t,p*p+t*t])
        def distance(first,second,separation):
            c1,s1,d1=first;c2,s2,d2=second;k=cosines[separation]
            return normalize([2*h2*(one-k)*d1*d2+2*hr*(one-k)*(c1*d2+c2*d1)
                              +2*r2*(d1*d2-k*c1*c2-s1*s2),d1*d2])
        tips=[[P(u),one],[P(v),one]]
        for forward in walk:tips.append(partner(tips[-2],tips[-1]) if forward else tips[-2])
        circles=[circle(tip) for tip in tips]
        n02,d02=distance(circles[0],circles[2],2);n13,d13=distance(circles[1],circles[3],2);n03,d03=distance(circles[0],circles[3],3)
        nx=(2*d02-n02)*d13*d03;ny=(n13-2*d13)*d02*d03
        nz=n02*d13*d03+n13*d02*d03-n03*d02*d13-d02*d13*d03;den=2*d02*d13*d03
        nx,ny,nz,den=normalize([nx,ny,nz,den])
        numerator=zero;nums=[nx,ny,nz]
        for p in nums+[den]:
            _poly_preflight(p,'Gram substitution',degree_bound=gram_degree*int(p.total_degree()))
        powers={(j,k):nums[j]**k for j in range(3) for k in range(gram_degree+1)}
        dp={i:den**i for i in range(gram_degree+1)}
        for monomial,coefficient in H.terms():
            term=P(coefficient)*dp[gram_degree-sum(monomial)]
            for j,power in enumerate(monomial):term*=powers[j,power]
            numerator+=term
        _poly_preflight(numerator,'Gram pseudoremainder',
                        degree_bound=int(numerator.degree(u))+2*max(0,int(numerator.degree(v))-1))
        remainder=numerator.reorder(v,u).prem(fp).reorder(u,v)
        if remainder.degree(v)>1:raise _Unsupported('Closure reduction did not become linear')
        coefficients=remainder.rep.to_dict()
        h0=S.Poly.from_dict({(i,):c for (i,j),c in coefficients.items() if j==0},u,domain=K)
        h1=S.Poly.from_dict({(i,):c for (i,j),c in coefficients.items() if j==1},u,domain=K)
        _poly_preflight(h0,'closure norm',degree_bound=2+2*max(int(h0.degree()),int(h1.degree())))
        resultant=S.Poly(A0*u*u+B0,u,domain=K)*h0**2-S.Poly(3*u,u,domain=K)*h0*h1+S.Poly(B0*u*u+C0,u,domain=K)*h1**2
        if resultant.is_zero:raise _Unsupported('Closure leaves a continuous parameter component')
        if resultant.degree()>512:raise _Unsupported('Optional closure resultant degree exceeded')
        _resultant_preflight(den.reorder(v,u),fp,'denominator resultant')
        pole=den.reorder(v,u).resultant(fp)*S.Poly(A0*u*u+B0,u,domain=K)
        _strip_supported_projection(pole,cutset)
        for common in cancelled:
            if common.degree(v)>0:_resultant_preflight(common.reorder(v,u),fp,'cancelled-chart resultant')
            projection=(S.Poly.from_dict({(i,):c for (i,j),c in common.rep.to_dict().items()},u,domain=K)
                        if common.degree(v)==0 else common.reorder(v,u).resultant(fp))
            _strip_supported_projection(projection,cutset)
        raw_degree=resultant.degree()
        while True:
            common=_univariate_gcd(resultant,pole)
            if common.degree()<=0:break
            resultant=resultant.exquo(common)
        _poly_preflight(resultant,'closure factorization')
        factors=resultant.factor_list()[1]
        report('eliminant',walk=list(walk),gram_degree=gram_degree,raw_degree=raw_degree,degree=resultant.degree(),
               factors=[dict(degree=p.degree(),multiplicity=int(m)) for p,m in factors])
        yield dict(walk=list(walk),raw_degree=raw_degree,degree=resultant.degree()),factors


def _filter_factor(item, factor, metrics, report):
    K, A0, B0, C0, h20, hr0, r20, cosine0, lam0, chord2 = metrics
    u = S.Symbol("u")
    modulus=factor.monic()
    inverse_cache={}

    class E:
        def __init__(self,value):
            self.p=value.rem(modulus) if isinstance(value,S.Poly) else S.Poly(value,u,domain=K).rem(modulus)
        def __add__(self,other):
            if hasattr(other,'s') and hasattr(other,'r'):return NotImplemented
            other=convert(other);return E(self.p+other.p)
        __radd__=__add__
        def __neg__(self):return E(-self.p)
        def __sub__(self,other):
            if hasattr(other,'s') and hasattr(other,'r'):return NotImplemented
            return self+-convert(other)
        def __rsub__(self,other):return convert(other)+-self
        def __mul__(self,other):
            if hasattr(other,'s') and hasattr(other,'r'):return NotImplemented
            other=convert(other);return E(self.p*other.p)
        __rmul__=__mul__
        def inv(self):
            if self.p not in inverse_cache:
                inverse_cache[self.p]=S.invert(self.p,modulus)
            return E(inverse_cache[self.p])
        def __truediv__(self,other):
            if hasattr(other,'s') and hasattr(other,'r'):return NotImplemented
            return self*convert(other).inv()
        def __rtruediv__(self,other):return convert(other)*self.inv()
        def __pow__(self,n):
            if n<0:return self.inv()**(-n)
            result=one;value=self
            while n:
                if n&1:result=result*value
                n>>=1
                if n:value=value*value
            return result
        def zero(self):return self.p.is_zero
    def convert(value):return value if isinstance(value,E) else E(value)
    zero,one=E(0),E(1)
    U=E(u);A,B,C=map(E,(A0,B0,C0))
    alpha=-3*U/(A*U*U+B);beta=-(B*U*U+C)/(A*U*U+B)

    class Q:
        def __init__(self,r=0,s=0):self.r,self.s=convert(r),convert(s)
        def __add__(self,other):
            other=lift(other);return Q(self.r+other.r,self.s+other.s)
        __radd__=__add__
        def __neg__(self):return Q(-self.r,-self.s)
        def __sub__(self,other):return self+-lift(other)
        def __rsub__(self,other):return lift(other)+-self
        def __mul__(self,other):
            other=lift(other);ss=self.s*other.s
            return Q(self.r*other.r+ss*beta,self.r*other.s+self.s*other.r+ss*alpha)
        __rmul__=__mul__
        def inv(self):
            norm=self.r*self.r+self.r*self.s*alpha-self.s*self.s*beta
            inverse=norm.inv();return Q((self.r+self.s*alpha)*inverse,-self.s*inverse)
        def __truediv__(self,other):return self*lift(other).inv()
        def __rtruediv__(self,other):return lift(other)*self.inv()
        def __pow__(self,n):
            result=Q(1);value=self
            while n:
                if n&1:result=result*value
                n>>=1
                if n:value=value*value
            return result
    def lift(value):return value if isinstance(value,Q) else Q(value)

    h2,hr,r2=map(E,(h20,hr0,r20))
    cosine=E(cosine0);cosines={0:one,1:cosine}
    for i in range(2,5):cosines[i]=2*cosine*cosines[i-1]-cosines[i-2]
    lam=E(lam0)

    def following(prev,cur,forward):
        return -3*cur/(cur*cur*A+B)-prev if forward else prev
    def tips_at(first,second):
        tips=[first,second]
        for forward in item['walk']:tips.append(following(tips[-2],tips[-1],forward))
        return tips
    circle_cache={}
    def circle(parameter):
        key=(parameter.r.p,parameter.s.p) if isinstance(parameter,Q) else parameter.p
        if key not in circle_cache:
            squared=parameter*parameter
            inverse=(1+squared).inv()
            circle_cache[key]=((1-squared)*inverse,2*parameter*inverse)
        return circle_cache[key]
    def distance(first,second,separation):
        c1,s1=circle(first)
        c2,s2=circle(second)
        k=cosines[separation]
        return (1-k)*2*h2+(c1+c2)*(1-k)*2*hr+(1-c1*c2*k-s1*s2)*2*r2
    def grams(tips):
        d02=distance(tips[0],tips[2],2);d13=distance(tips[1],tips[3],2);d03=distance(tips[0],tips[3],3)
        return 1-d02/2,(d13-2)/2,(d02+d13-d03-1)/2
    def closure(X,Y,Z):
        L=lam
        return (X*X*Y*Y*L*L-X*Y*Z*L*L+Z*Z*L*L/4-L*L/4
                -X*X*Y*L+X*Y*Y*L+X*Z*L/2-X*L/2-Y*Z*L/2+Y*L/2
                -3*X*X/4+2*X*Y*Z-X*Y/2-3*Y*Y/4-Z*Z+Z/2+S.Rational(1,2))
    tips=tips_at(Q(U),Q(0,1))
    H=closure(*grams(tips))
    report('quadratic_closure', h1_zero=H.s.zero(), h0_zero=H.r.zero())
    if H.s.zero():return {'status':'unsupported','reason':'closure does not give unique v'}
    V=-H.r/H.s
    if not (V*V-alpha*V-beta).zero():
        raise _Unsupported('Recovered parameter does not satisfy the initial biquadratic')
    tips=tips_at(U,V)
    X,Y,Z=grams(tips)
    if not closure(X,Y,Z).zero():
        raise _Unsupported('Recovered parameters do not satisfy the first closure')
    determinant=1+2*X*Y*Z-X*X-Y*Y-Z*Z
    report('recovered', gram_zero=determinant.zero())
    rank_deficient=determinant.zero()
    inverse_det=determinant.inv() if not rank_deficient else None
    # Adjugate of [[1,X,Z],[X,1,Y],[Z,Y,1]].
    adj=[[1-Y*Y,Y*Z-X,X*Y-Z],
         [Y*Z-X,1-Z*Z,X*Z-Y],
         [X*Y-Z,X*Z-Y,1-X*X]]
    rhs=[one/2,-lam/2,one/2-lam*Y]
    dual=([sum((rhs[j]*adj[j][i] for j in range(3)),zero)*inverse_det for i in range(3)]
          if not rank_deficient else None)
    coaxial = all((tip-U).zero() for tip in tips)
    if chord2 is None:
        return {'status':'coaxial' if coaxial else 'unsupported', 'reason':'first four tips share a parameter' if coaxial else 'noncoaxial closure remains'}
    branches=[]
    for forward in (0,1):
        fifth=following(tips[-2],tips[-1],forward)
        all_tips=tips+[fifth]
        d={}
        for i in range(5):
            for j in range(i+1,5):d[i,j]=distance(all_tips[i],all_tips[j],j-i)
        if not all((d[i,i+1]-1).zero() for i in range(4)):
            raise _Unsupported('Propagated parameters do not have unit adjacent chords')
        af=(d[0,3]+d[1,4]-d[0,4]-d[1,3])/2
        df=(d[2,3]+d[1,4]-d[2,4]-d[1,3])/2
        ef=(d[2,4]-2)/2
        if rank_deficient:
            # Necessary Gram(a,d,f,W) determinant, valid without divisions
            # and regardless of the rank of the new three-vector frame.
            k=[one/2,-lam/2,-lam*df+ef+(2-E(chord2))/2]
            new_adj=[[1-df*df,df*af-X,X*df-af],
                     [df*af-X,1-af*af,X*af-df],
                     [X*df-af,X*af-df,1-X*X]]
            residual=1+2*X*df*af-X*X-df*df-af*af-sum(
                (k[i]*new_adj[i][j]*k[j] for i in range(3) for j in range(3)),zero)
        else:
            residual=sum((dual[i]*h for i,h in enumerate((af,df,ef))),zero)+lam*df-ef+(E(chord2)-2)/2
        gcd=modulus.gcd(residual.p)
        branches.append({'next_walk':forward,'residual_zero':residual.zero(),'gcd_degree':gcd.degree(),
                         'residual_degree':None if residual.zero() else residual.p.degree(),
                         'coaxial':coaxial and (fifth-U).zero()})
        report('next_branch',**branches[-1])
    retained=[branch for branch in branches if branch['gcd_degree'] != 0]
    status=('excluded' if not retained else 'coaxial' if all(branch['coaxial'] for branch in retained) else 'unsupported')
    return {'status':status,'branches':branches,'modulus_degree':modulus.degree(),
            'rank_deficient':rank_deficient,'v_equals_u':(V-U).zero()}



def _compute(cosine,apothem2,chord2,closure_size=5):
    started=time.monotonic();events=[]
    def report(stage,**values):events.append(dict(stage=stage,**values))
    try:
        metrics=_metric_data(cosine,apothem2,chord2,closure_size)
        cutset,exceptional=_exceptional_fibres(metrics)
        factors_proof=[]
        for item,factors in _projective_eliminants(metrics,cutset,report):
            for polynomial,multiplicity in factors:
                if polynomial.degree()>64:raise _Unsupported('Optional closure factor degree exceeded')
                _poly_preflight(polynomial,'ordered root isolation')
                roots=OrderedRootIsolator(polynomial).isolate()
                evidence=dict(walk=item['walk'],degree=polynomial.degree(),multiplicity=int(multiplicity),
                              real_roots=roots['real_roots'])
                if not roots['real_roots']:
                    evidence.update(status='excluded',reason='Exact ordered-field Sturm count is zero')
                else:
                    evidence.update(_filter_factor(item,polynomial,metrics,report))
                    if evidence['status']=='unsupported':
                        raise _Unsupported(evidence.get('reason','A noncoaxial closure component remains'))
                factors_proof.append(evidence)
        result=dict(status='coaxial_only' if any(p['status']=='coaxial' for p in factors_proof) else 'empty',complete=True,
                    proof=dict(closure_size=closure_size,method='Projective QRT closure, complete exceptional fibres, ordered-field Sturm and exact residue consistency',
                               coefficient_degree=metrics[0].mod.degree(),exceptional=exceptional,
                               factors=factors_proof,tip_count=5 if chord2 is not None else 4,
                               events=events,seconds=time.monotonic()-started))
        if result['status']=='empty':result['poses']=[]
        return result
    except (ArithmeticError,ValueError,TypeError,NotImplementedError,Undecided,_Unsupported,
            S.polys.polyerrors.PolynomialError,S.polys.polyerrors.CoercionFailed,
            S.polys.polyerrors.NotInvertible) as error:
        return dict(status='unsupported',complete=False,reason=str(error),
                    proof=dict(events=events,seconds=time.monotonic()-started))


@lru_cache(maxsize=32)
def _cached(cosine,apothem2,chord2,closure_size):
    return _compute(cosine,apothem2,chord2,closure_size)



def metric_cache_key(step_cosine,edge_apothem_squared,*,next_chord_squared=None,closure_size=5):
    """Exact, embedding-preserving JSON key for completed optional proofs."""
    return dict(schema='circle-chain-metric-v1',closure_size=int(closure_size),
                cosine=encode_scalar(S.sympify(step_cosine)),
                apothem_squared=encode_scalar(S.sympify(edge_apothem_squared)),
                next_chord_squared=None if next_chord_squared is None else encode_scalar(S.sympify(next_chord_squared)))


def certify_coaxial_only(step_cosine,edge_apothem_squared,*,next_chord_squared=None,closure_size=5):
    """Certify a common tip-circle parameter, or return an explicit fallback.

    Inputs are exact scalar metrics for unit anchor edges and equilateral
    attached triangles. The first closure is a regular square or pentagon. If supplied,
    ``next_chord_squared`` is the prescribed chord from its far corner to a
    fifth unit tip. A successful result is exhaustive for these necessary
    equations; it does not assert that any placement exists or is embedded.
    All radial signs and real height branches remain the caller's obligation.
    """
    if not isinstance(closure_size,(int,S.Integer)) or closure_size not in (4,5):
        return dict(status='unsupported',complete=False,reason='Supported closing polygon sizes are four and five')
    closure_size=int(closure_size)
    values=[S.sympify(step_cosine),S.sympify(edge_apothem_squared)]
    if next_chord_squared is not None:next_chord_squared=S.sympify(next_chord_squared)
    try:_scalar_preflight(values+[next_chord_squared])
    except _Unsupported as error:return dict(status='unsupported',complete=False,reason=str(error))
    if any(value.has(S.Float) or value.free_symbols for value in values+([] if next_chord_squared is None else [next_chord_squared])):
        return dict(status='unsupported',complete=False,reason='Circle-chain metrics must be exact algebraic constants')
    if any(value.is_real is not True for value in values+([] if next_chord_squared is None else [next_chord_squared])):
        return dict(status='unsupported',complete=False,reason='Circle-chain metrics must be real constants')
    from .optional_work import metric_cached,metric_begin,metric_complete
    key=metric_cache_key(*values,next_chord_squared=next_chord_squared,closure_size=closure_size)
    try:
        saved=metric_cached(key)
        if saved is not None:return saved
        if not metric_begin(key):
            return dict(status='unsupported',complete=False,reason='This exact optional metric exceeded an earlier worker allowance')
    except ValueError as error:
        return dict(status='unsupported',complete=False,reason=str(error))
    result=copy.deepcopy(_cached(*values,next_chord_squared,closure_size))
    if result.get('complete') is True and result.get('status') in ('coaxial_only','empty'):
        metric_complete(key,result)
    return result
