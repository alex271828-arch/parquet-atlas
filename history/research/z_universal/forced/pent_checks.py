"""Local bounds for high.tex, small.tex and triangle.tex. No catalogue."""
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 144
rad = arb.pi()/180
c = lambda x:(x*rad).cos()
s = lambda x:(x*rad).sin()
A = lambda x:x.acos()/rad
b,d,f = c(108),s(108),s(60)
Y = A((1-b)/(2*d*f))
M = A(-b/(2*d*f))
mu = A(-(1+b)/(2*d*f))
nu = 180-mu
tau = A((-arb(1)/4-b)/(f*f))
alpha = A(arb(1)/3)
beta = 180-alpha


def z(t):
    return b/2-d*f*c(t)


def quad(w, a):
    # Sectors w in order and fold a between first and second.
    x,y,r,t = w
    D = A(c(x)*c(y)-s(x)*s(y)*c(a))
    def angle(i,j,k):
        return A((c(k)-c(i)*c(j))/(s(i)*s(j)))
    return (a,180-angle(y,D,x)-angle(r,D,t),
            180-angle(r,t,D),180-angle(x,D,y)-angle(t,D,r))


def D(a):
    return quad((108,60,108,60),a)[1]


def J(a,e):
    return (b-2*d*f*(c(a)+c(e))-3*b*c(a)*c(e)+3*s(a)*s(e))/4


def K(a,e):
    return (1-3*(c(a)+c(e)+c(a)*c(e))+6*s(a)*s(e))/8


def Z3(a):
    return (1-3*c(a))/4


def W(a,e):
    return K(a,e)-Z3(e)


X = A(arb(5).sqrt()/3)
x = quad((120,60,108,60),X)[3]
y = D(M)

def h3(t,q):
    return b*Z3(q)-d*f*c(t)*(1+c(q))/2+d*f*s(t)*s(q)

if __name__ == '__main__':
    from itertools import permutations
    for sides in [(60,120,168), (108,120,120)]:
        for l,r,t in permutations(sides):
            assert 180-A((c(t)-c(l)*c(r))/(s(l)*s(r))) < 94
    assert 180-Y > 142
    assert 180-A(z(D(180-Y))) < 14
    assert arb('85.48')<tau<arb('85.49')
    delta = D(mu)
    assert arb('8.36') < delta < arb('8.38')
    assert 13 < quad((120,60,108,60),tau)[3] < 14
    assert 77 < quad((120,60,60,60),tau)[3] < 78
    for w in [(108,60,60,120),(108,60,120,60)]:
        assert 51 < quad(w,delta)[1] < 60
    assert 111 < quad((108,60,60,108),delta)[1] < 112
    for w in [(108,60,120,60),(108,120,60,60),(108,60,108,60)]:
        assert quad(w,nu)[3] < arb('20.3')
    for v in (arb('20.3'),Y):
        assert J(nu,v) > arb(1)/2+z(v)
    _,h,_,m0=quad((108,120,60,60),M)
    assert arb('14.35') < h < arb('14.36')
    assert arb('3.5469') < m0 < arb('3.5470')
    assert quad((108,60,120,60),M)[3] < arb('1.77')
    assert J(M,Y)>arb(1)/2+z(Y)
    assert quad((108,60,60,108),m0)[1] > 148
    assert quad((60,60,60,60),148)[1] < 17
    assert 94 < beta
    assert 77 < quad((120,60,108,60),h)[3] < 78
    assert 14 < quad((120,60,108,60),alpha)[3] < 15
    assert 38 < quad((60,60,60,60),beta)[1] < 39
    assert 8 < quad((60,60,108,108),beta)[1] < 9
    assert W(alpha,h)>b
    assert D(M)<16
    print('All local bounds checked.', 'm0',m0, 'h',h)

    # Bounds for the reversed trapezoid and two upper F vertices.
    rho = A((b*b-c(60))/(d*d))
    assert 15 < y < 16
    assert 116 < rho < 117
    assert 8 < quad((108,108,60,60),rho)[1] < 9
    assert A((b*b-b)/(d*d)) < 64
    assert quad((108,60,120,60),arb("5.34"))[1] < alpha
    assert quad((108,60,60,120),y)[1] > 30
    assert quad((108,60,60,108),y)[1] > 70
    assert quad((108,60,60,120),6)[3] < 71
    assert J(m0,71) < -arb(1)/2
    assert D(65) < 21
    assert quad((108,60,120,60),25)[3] < 25
    assert quad((108,60,120,60),M)[1] < 14
    print('Reversed base and paired 3336 bounds checked.')
    assert h3(94,x)>arb(1)/2+z(94)

    # Local pentagon estimates. All endpoints are computed from their exact formulas.
    L = A(-3*b/(2*d*f))
    assert arb('55.75') < L < arb('55.76')
    assert D(L)<arb('24.5')
    assert J(arb('8.12'),L)<-arb(1)/2
    for t in (L,180):
        for e in (arb('24.5'),Y):
            assert J(t,e)>arb(1)/2+z(e)
    assert quad((108,60,60,108),y)[3]>85
    print('Pentagon comparisons passed.')
