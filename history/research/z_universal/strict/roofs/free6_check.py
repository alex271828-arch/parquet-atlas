"""Local 3336 tests under ordinary pentagon stars. All angles are degrees."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'forced'))
from pent_checks import arb, c, s, b, A, X, Y, alpha, beta, K, Z3, quad

if not __debug__:
    raise RuntimeError("Enable assertions")

F = lambda a: quad((120,60,60,60), a)
D4 = lambda a: quad((60,60,60,60), a)
C6 = lambda r: quad((120,60,108,60), r)
E = lambda a: quad((108,60,60,108), a)
H = lambda a: quad((108,60,60,120), a)

def envelope(fn, x):
    """Enclose monotone transfers."""
    return tuple(u.union(v) for u,v in zip(fn(x.lower()),fn(x.upper())))

class Empty(Exception):
    pass

def root(t):
    if t < 0:
        raise Empty
    if t > 0:
        return t.sqrt()
    return arb(0.5, 0.5)*t.upper().sqrt()

def m_cos(a,r):
    """Fold list a,r,m,w,q. Enclose cos m."""
    h = K(a,r)
    if h < -arb(1)/2:
        raise Empty
    if not -1 < h < 1:
        return
    height = root(1-1/(2*(1+h)))
    t = Z3(a)
    normal = root(1-(arb(1)/4-h*t+t*t)/(1-h*h))
    product = (arb(1)/2+t)/(2*(1+h)) - height*normal
    return (1-4*product)/3

def reject(a,r):
    _,t,u,op = envelope(F,a)
    if r>t:
        return True
    _,j,k,ro = envelope(C6,r)
    if ro>u or ro>61 or ro<16:
        return True
    for v,h,l in ((a,r,j),(op,ro,k)):
        if l<Y and l>8:
            m = m_cos(v,h)
            if m is None:
                continue
            if m<c(h) or m>c(envelope(H,l)[1]):
                if not m.overlaps(c(envelope(E,l)[1])):
                    return True
    return False

def count(ar,rr,dep=40):
    try:
        if reject(*(arb(l).union(arb(h)) for l,h in (ar,rr))):
            return 1
    except Empty:
        return 1
    if dep==0:
        raise ArithmeticError(ar,rr)
    if ar[1]-ar[0]>rr[1]-rr[0]:
        l,h=ar
        m=(l+h)/2
        return count((l,m),rr,dep-1)+count((m,h),rr,dep-1)
    l,h=rr
    m=(l+h)/2
    return count(ar,(l,m),dep-1)+count(ar,(m,h),dep-1)

if __name__ == '__main__':
    assert D4(80)[1]>61 and D4(beta)[1]>22 and C6(22)[1]<Y
    assert C6(61)[3]>16 and F(81)[3]>81 and F(81)[1]<35 and F(100)[1]<13
    print('Parallelogram terminal boxes', count((81,100),(16,35)))

def f_at(a):
    if a is alpha:
        return alpha,alpha,arb(0),beta
    if a is beta:
        return beta,arb(0),alpha,alpha
    return F(a)

def interval_ends(fn,x,y):
    return tuple(u.union(v) for u,v in zip(fn(x),fn(y)))

def paired(l,h,depth=24):
    _,u,r,_=interval_ends(f_at,l,h)
    v=interval_ends(D4,l,h)[1]
    k=K(u,v)
    equation=(arb(1)/2-k)**2-(1-Z3(v))/2
    if equation>0 or equation<0:
        return 1
    if l>84 and h<85 and 39<r<42 and Z3(45)<k<Z3(50):
        return 1
    if depth==0:
        raise ArithmeticError(l,h)
    m=(l+h)/2
    return paired(l,m,depth-1)+paired(m,h,depth-1)

if __name__=='__main__':
    from pent_checks import W
    assert F(84)[1]<31 and D4(85)[1]>50
    assert D4(105)[1]>X and F(105)[2]>61 and E(19)[1]<61 and H(19)[1]>5
    assert F(105)[1]<5
    for i in [39,42]:
        for j in [45,50]:
            assert W(i,j)>b and W(j,i)>b
    print('Paired trapezoids terminal intervals', paired(alpha,beta))

from pent_checks import y, D, W
from upper_check import remaining, Infeasible
C = lambda a: quad((108,60,120,60), a)
half = arb(1)/2

def from_r(r):
    # cos r = cos a + 2/3.
    a=A(c(r)-arb(2)/3)
    u=envelope(F,a)[1]
    return a,u

def bad_triangle(j,Hcos):
    return (Hcos<c(envelope(C,j)[1]) or Hcos>c(envelope(H,j)[1])) and \
            not Hcos.overlaps(c(envelope(E,j)[1]))

def other_end(a,q,e):
    # S is G. At V the flanks beyond q,a are w,v respectively.
    if not e<c(19):
        return False
    w,_,_ = remaining(q,60,c(a),60)
    return w<c(61) or (e>c(Y) and bad_triangle(A(e),w))

def hh(t):
    _,n,r,_=envelope(H,t)
    a,u=from_r(r)
    if not n<u:
        return False
    # S apex
    try:
        h,q,_=remaining(c(n),60,c(u),60)
        if not (q<c(u) or bad_triangle(t,h)):
            return False
    except Infeasible:
        pass
    # S of type G
    q,j,e=remaining(c(u),60,c(n),108)
    if not j.overlaps(c(envelope(lambda x:(D(x),),t)[0])):
        return True
    return other_end(a,q,e)

def apex(r):
    a,u=from_r(r)
    n,_,h=remaining(c(r),60,c(r),60)
    if n<c(61) or h<c(73):
        return True
    q,j,e=remaining(c(u),60,n,108)
    if j>c(arb('8.12')) or j<c(Y):
        return True
    # When j < Y the triangle and j > 8.12 allow this transfer.
    if j<c(8) and j>c(Y) and bad_triangle(A(j),h):
        return True
    return other_end(a,q,e)

def verify(fn,l,h,depth=28):
    try:
        if fn(l.union(h)):
            return 1
    except Infeasible:
        return 1
    if depth==0:
        raise ArithmeticError(fn,l,h)
    m=(l+h)/2
    return verify(fn,l,m,depth-1)+verify(fn,m,h,depth-1)

if __name__=='__main__':
    assert W(25,25)>b and from_r(arb(25))[1]>X and H(18)[1]>25 and C(18)[1]<X
    assert E(19)[1]<61
    assert from_r(X)[1]<28 and from_r(X)[1]>27 and H(y)[1]>30
    assert K(28,28)<-half
    for u in (27,28):
        assert W(u,X)>b and W(X,u)>b
    assert K(34,34)<-half and K(54,54)>Z3(73)
    print('H,H terminal intervals',verify(hh,y,Y))
    print('Upper apex terminal intervals',verify(apex,arb(34),arb(54)))
