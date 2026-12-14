"""Two free 3336 corners above a small side. Arb arithmetic, degrees."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'forced'))
from pent_checks import arb as A, c, s, b, d, f, X, M, J, K, quad, D
from flint import ctx

ctx.prec = 120
u = A(1) / 2
zero = A(0)

def root(z):
    if z < 0:
        raise Infeasible
    if z > 0:
        return z.sqrt()
    return z.upper().sqrt() * A('0.5','0.5')

def sn(z):
    return root(1-z*z)

class Infeasible(Exception):
    pass

def dot(x, y):
    return sum(i*j for i,j in zip(x,y))

def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))

def frame(l,central,r):
    # Folds at rays 1 and 2, outer sectors 60, middle sector central.
    g,s0=c(central),s(central)
    return ((u,-f*l,f*sn(l)),(A(1),zero,zero),(g,s0,zero),
            (g*u-f*s0*r,s0*u+f*g*r,f*sn(r)))

def remaining(l,central,r,last):
    # The sector list starting at the first ray is 60,central,60,last,60.
    a,e,h,z=frame(l,central,r)
    t=dot(a,z)
    r3=c(last)
    v=cross(z,a)
    norm=root(f*f*s(last)**2-(t-u*r3)**2)
    x=tuple(((u-r3*t)*i+(r3-u*t)*j-norm*k)/(1-t*t) for i,j,k in zip(a,z,v))
    return ((u*u-dot(e,x))/(f*f), (u*r3-dot(h,x))/(f*s(last)),
            (u*r3-t)/(f*s(last)))

def test(m):
    Q,T,C = remaining(c(m),108,c(M),60)
    # Q = cos q at the leg, T = cos t on the far side, C = cos g between them.
    if Q > u*2/3:
        raise Infeasible
    if not (Q > c(86) and T > c(15) and C > c(15)):
        return
    z = -u*u-f*f*Q
    v = (-u-u*z)/(f*sn(z))
    w = (u-u*z)/(f*sn(z))
    P = sn(v)*sn(w)-v*w
    R = Q + 2*A(1)/3
    L = remaining(T,60,c(X),108)[0]
    if not (P<c(26) and L>c(23) and (C>c(13) or (P<c(55) and L<c(17)))):
        return

    # At J four successive acute sectors have internal folds l,g,p.
    a,e,h,y=frame(L,60,C)
    k=cross(h,y)
    x=tuple(u*i-P*(j-u*i)+sn(P)*n for i,j,n in zip(y,h,k))
    if not dot(x,a).overlaps(b):
        return 'four sectors'
    j = (u*b-dot(a,y))/(f*d)
    drop = b*(u*u-f*f*R)-d*f*j*u*(1+R)+d*f*sn(j)*sn(R)
    if j>c(16) and drop < -u:
        return 'triangle tip'

def boxes(l,r,n=0):
    try:
        ans=test(l.union(r))
        if ans:
            return {ans:1}
    except Infeasible:
        return {'no link':1}
    if n==32:
        raise ArithmeticError((l,r))
    m=(l+r)/2
    a=boxes(l,m,n+1)
    for k,v in boxes(m,r,n+1).items():
        a[k]=a.get(k,0)+v
    return a

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    assert J(A('1.7639'), M)<-u
    assert quad((108,120,60,60),M)[3] < A('3.5470')
    assert quad((108,60,120,60),M)[3]<A('1.77')
    assert quad((108,60,120,60),0)[2]>13
    t=quad((108,60,120,60),M)[1]
    assert t<15 and remaining(c(t),60,c(X),108)[0]>c(5)
    assert D(65)<21 and 15<D(M)<16
    assert K(15,X)<-u and K(23,15)<-u
    for n in [60,108,120]:
        assert quad((60,60,60,n),X)[1]>15
    assert quad((60,60,120,108),X)[1]>15
    print(boxes(A('1.7639'),A('3.5470')))
