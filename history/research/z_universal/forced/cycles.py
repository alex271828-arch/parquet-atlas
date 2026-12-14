"""Check high mixed cycles. Uses degrees and outward-rounded Arb balls."""
from flint import arb as A, ctx, arb_mat
from itertools import product
if not __debug__:
    raise ValueError("Enable assertions")
ctx.prec = 100
unit=A.pi()/180
def c(t):return (unit*t).cos()
def s(t):return (unit*t).sin()
def ac(v):return v.acos()/unit
b,d,f=c(108),s(108),s(60)
M=ac(-b/(2*d*f))
L=ac((1+b)/(2*d*f))
def z(t):return b/2-d*f*c(t)
def partner(t):
    h=z(t)
    B=(1-h*h).sqrt()
    return 180-ac((A('0.5')-b*h)/(d*B))-ac((b-h/2)/(f*B))

def X(t):
    return arb_mat([[1,0,0],[0,c(t),-s(t)],[0,s(t),c(t)]])
def Z(t):
    return arb_mat([[c(t),-s(t),0],[s(t),c(t),0],[0,0,1]])
def trace(R):
    return R[0,0]+R[1,1]+R[2,2]
I=X(0)
Y=arb_mat([[-1,0,0],[0,1,0],[0,0,-1]])
T=Z(72)
U=X(M)*Z(-120)*X(-M)
def D(lo,hi):
    t=A(lo).union(A(hi))
    a=partner(lo).union(partner(hi))
    return T*X(a)*Z(-60)*X(t)*Y

def words():
    for k in (3,4):
        for types in product("TU",repeat=k):
            if "U" not in types:continue
            for switches in product(("","D"),repeat=k):
                w=''.join(a+b for a,b in zip(types,switches))
                if w.count("D")%2: continue
                if w!=min(v[i:]+v[:i] for v in (w,w[::-1]) for i in range(len(w)) if v[i]!='D'): continue
                if k*72+48*w.count("U")+23*w.count("D")<360: continue
                yield w

def product_trace(w):
    J=I
    for a in w:
        J=J*dict(T=T,U=U,D=D(M,M))[a]
    return trace(J)

def test(lo=65,hi=115,l=65,h=115):
    t=trace(T*D(lo,hi)*T*D(l,h))
    if -1<t<3:return 1
    assert max(hi-lo,h-l)>1.e-5,(lo,hi,l,h)
    if hi-lo>=h-l:
        m=(lo+hi)/2
        return test(lo,m,l,h)+test(m,hi,l,h)
    m=(l+h)/2
    return test(lo,hi,l,m)+test(lo,hi,m,h)

if __name__=='__main__':
    assert 65<L<66 and 79<M<80
    assert 180-ac(z(partner(65)))<23
    assert 1-2*(b-z(10)/2)**2/(f*f*(1-z(10)**2))> -A(1)/3
    W=list(words())
    assert len(W)==28
    S=[w for w in W if not product_trace(w)<3]
    assert sorted(S)==['TDUDTT','UUU']
    print("Words with 553 after turning and reflection",len(W))
    print("Remaining",S)
    print("Alternating case, terminal boxes",test())
