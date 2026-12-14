"""Arb enclosures for pure extraordinary vertices. Units are degrees."""
from pent_checks import arb, c, s, b, A, X, Y, y, x, K, W, Z3, quad
if not __debug__:
    raise RuntimeError('Run without -O')
alpha = A(arb(1)/3)
beta = 180-alpha
F = lambda a: quad((120,60,60,60),a)
D4 = lambda a: quad((60,60,60,60),a)
Hstar = lambda a: quad((108,60,60,120),a)
C = lambda a: quad((108,60,120,60),a)
C6 = lambda r: quad((120,60,108,60),r)
E = lambda a: quad((108,60,60,108),a)
small = arb('8.12')
assert C(small)[1] < 61 and Hstar(small)[1] < 53
assert E(y)[1]<73 and E(18)[1]<68 and E(19)[1]<61 and E(arb('21.6'))[1]<53
assert E(18)[3]>79 and Hstar(arb('21.6'))[1]>19
assert Hstar(y)[3]<arb('48.3') and C6(53)[2]>arb('48.3')
assert D4(80)[1]>61 and D4(73)[1]>68 and D4(105)[1]>X
assert F(81)[3]>81 and F(100)[1]<13 and F(105)[1]<5
assert K(62,73)<Z3(105) and K(25,73)<0 and W(25,25)>b
assert K(74,19)>Z3(53) and F(74)[1]>50
assert K(53,53)<Z3(72) and K(50,53)<0 and K(72,18)<Z3(50)
assert F(72)[1]>57
for i,j in ((19,50),(18,57)):
    for u in (j,71):
        for q in (i,71):
            assert W(u,q)>b and W(q,u)>b
print('Pure-star endpoint tests passed.')

def envelope(fn,x):
    return tuple(arb(a).union(arb(b)) for a,b in zip(fn(x.lower()),fn(x.upper())))

class No(Exception):
    """An impossible link for every point of the box."""


def root(t):
    if t < 0:
        raise No
    if not t > 0:
        return arb(0.5, 0.5)*t.upper().sqrt()
    return t.sqrt()


def link(a, r):
    """Folds a,r,m,w,q in cyclic order. Return cosines of q,m,w.

    The closing ray lies across diagonal 03 from both rays 1 and 2.
    Its orthogonal projection to span(0,3) is (u0+u3)/(2(1+h)).
    """
    h = K(a,r)
    if h < -arb(1)/2:
        raise No
    if not -1 < h < 1:
        raise ValueError
    height = root(1-1/(2*(1+h)))
    def crease(t):
        # Scalar products of the ray with the diagonal ends are 1/2 and t.
        normal = root(1-(arb(1)/4-h*t+t*t)/(1-h*h))
        product = (arb(1)/2+t)/(2*(1+h)) - height*normal
        return (1-4*product)/3
    return crease(Z3(r)), crease(Z3(a)), (1-4*h)/3


def done(a,r):
    _,t,u,op = envelope(F,a)
    if r>t:
        return True
    ro = envelope(C6,r)[3]
    if ro>u or ro>61 or ro<16:
        return True
    for p,h in ((a,r),(op,ro)):
        q,m,w = link(p,h)
        if not(q > c(19) and m>c(70) and w<c(68)):
            return False
    return True

def rec(ar,rr,dep=40):
    try:
        if done(*(arb(l).union(arb(h)) for l,h in (ar,rr))):
            return 1
    except No:
        return 1
    except ValueError:
        pass
    if dep==0:
        raise ArithmeticError(ar,rr)
    if ar[1]-ar[0]>rr[1]-rr[0]:
        l,h=ar
        m=(l+h)/2
        return rec((l,m),rr,dep-1)+rec((m,h),rr,dep-1)
    l,h=rr
    m=(l+h)/2
    return rec(ar,(l,m),dep-1)+rec(ar,(m,h),dep-1)

assert C6(61)[3]>16 and F(81)[1]<35
print('Parallelogram terminal boxes',rec((81,100),(16,35)))
