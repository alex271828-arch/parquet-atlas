"""A monic squarefree coprime basis for a finite denominator family in K[t].

No irreducible factorization and no parameter value is discarded. The caller
retains its original common denominator and all existing exceptional poles.
The native fraction field supplies exact cancellation/gcd computations.
"""

def degree(p):return p.numer.degree()

def monic(p,F):
    p=F(p)
    if not p or p.denom.degree()>0:raise ValueError('Nonzero polynomial required')
    leading=dict(p.numer.items())[(degree(p),)]
    return p/F(leading)

def gcd(a,b,F):
    """a,b monic nonzero polynomials: denominator(a/b)=b/gcd(a,b)."""
    return b/F((a/b).denom)

def build(F,common,denominators,check=lambda:None):
    D=monic(common,F);denominators=[monic(d,F)for d in denominators]
    if not degree(D):
        if any(degree(d)for d in denominators):raise ValueError('Common denominator misses a polynomial')
        return []
    derivative=F(F.ring.from_dict({(m[0]-1,):c*m[0]for m,c in D.numer.items()if m[0]}))
    squarefree=D/gcd(D,monic(derivative,F),F)
    factors=[squarefree]
    for d in denominators:
        check()
        if (D/d).denom.degree()>0:raise ValueError('Common denominator does not cover an imported denominator')
        refined=[]
        for factor in factors:
            pieces=[factor];remaining=d;index=0
            while index<len(pieces)and degree(remaining):
                check();part=pieces[index];shared=gcd(part,remaining,F)
                if not degree(shared):index+=1
                elif shared==part:remaining=remaining/part
                else:pieces[index:index+1]=[shared,part/shared]
            refined.extend(pieces)
        factors=refined
    return factors
