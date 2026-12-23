"""Exact integral coefficients for unit regular polygons of sizes 3 through 11.

Use the reductions for phi, sqrt(2), and 2*cos(2*pi/n) for n=7,9,11.
Equality of reduced coefficient arrays implies equality at the specified
real roots; none of the exclusion rules needs the converse.
"""
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from standard_support.certificates import cosine, S as TRIG_SCALE

# A scalar is its integral coefficient vector in the mixed-radix power basis.
# The first two entries are the historical Z[phi] pair. Trailing higher zero
# coordinates are discarded; keep both low entries for deterministic ordering.
ZERO, ONE, TWO, PHI = (0,0), (1,0), (2,0), (0,1)
REDUCE = ((1,1), (2,0), (1,2,-1), (-1,3,0), (-1,-3,3,4,-1))
STRIDES = (1,2,4,12,36)
OUTPUT_SCALE = 1 << 20


def clean(values):
    end = len(values)
    while end > 2 and values[end-1] == 0:
        end -= 1
    return tuple(values[:end])


def integer(n):
    return n, 0


@lru_cache(maxsize=65536)
def add(a,b):
    if len(a) == len(b) == 2:
        return a[0]+b[0], a[1]+b[1]
    if len(a)<len(b):
        a,b=b,a
    return clean([a[i]+b[i] for i in range(len(b))]+list(a[len(b):]))


@lru_cache(maxsize=32768)
def neg(a):
    return tuple(-x for x in a)


def sub(a,b):
    return add(a,neg(b))


@lru_cache(maxsize=256)
def power_terms(which,degree):
    reduction = REDUCE[which]
    if degree<len(reduction):
        return ((degree,1),)
    terms = {}
    for i,c in enumerate(reduction):
        if c:
            for j,v in power_terms(which,degree-len(reduction)+i):
                terms[j] = terms.get(j,0)+c*v
    return tuple((j,v) for j,v in terms.items() if v)


@lru_cache(maxsize=32768)
def monomial_product(i,j):
    factors = []
    for k,(stride,poly) in enumerate(zip(STRIDES,REDUCE)):
        power = (i//stride)%len(poly)+(j//stride)%len(poly)
        if power:
            factors.append([(p*stride,v) for p,v in power_terms(k,power)])
    result = []
    for term in product(*factors):
        v = 1
        for _,c in term:
            v *= c
        result.append((sum(p for p,_ in term),v))
    return tuple(result)


@lru_cache(maxsize=65536)
def mul(a,b):
    if len(a) == len(b) == 2:
        return a[0]*b[0]+a[1]*b[1], a[0]*b[1]+a[1]*(b[0]+b[1])
    if a==ZERO or b==ZERO:
        return ZERO
    if a==ONE:
        return b
    if b==ONE:
        return a
    out = {}
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y:
                    for k,c in monomial_product(i,j):
                        out[k] = out.get(k,0)+c*x*y
    return clean([out.get(k,0) for k in range(max(1,max(out,default=0))+1)])


def twice_cos(n):
    low = {3:integer(-1),4:ZERO,5:(-1,1),6:ONE,10:PHI}
    if n in low:
        return low[n]
    index = {7:4,8:2,9:12,11:36}[n]
    return (0,)*index+(1,)


def primitive(row,pivot):
    """Fraction-free row normalization; an overall scalar preserves the equality."""
    lead=row[pivot]
    if len(lead)==2:
        a,b=lead
        sign = 1 if a*a+a*b-b*b>0 else -1
        conj=(sign*(a+b),-sign*b)
        row={k:mul(q,conj) for k,q in row.items()}
    div=0
    for q in row.values():
        for x in q:
            div=gcd(div,x)
    return {k:tuple(x//div for x in q) for k,q in row.items()}


def interval_mul(a,b):
    t=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return min(t)//TRIG_SCALE,-(-max(t)//TRIG_SCALE)


@lru_cache(maxsize=180)
def monomial_bounds(k):
    if k==0:
        return TRIG_SCALE,TRIG_SCALE
    phi=(TRIG_SCALE+isqrt(5*TRIG_SCALE**2))//2
    rt2=isqrt(2*TRIG_SCALE**2)
    values=[(phi,phi+1),(rt2,rt2+1)]
    values.extend(tuple(2*x for x in cosine(n,1)) for n in (7,9,11))
    result=(TRIG_SCALE,TRIG_SCALE)
    for stride,poly,base in zip(STRIDES,REDUCE,values):
        for _ in range((k//stride)%len(poly)):
            result=interval_mul(result,base)
    return result


@lru_cache(maxsize=65536)
def bounds(q):
    lo=hi=0
    for i,a in enumerate(q):
        if a:
            l,r=monomial_bounds(i)
            x,y=a*l,a*r
            lo+=min(x,y)
            hi+=max(x,y)
    return lo*OUTPUT_SCALE//TRIG_SCALE,-(-hi*OUTPUT_SCALE//TRIG_SCALE)
