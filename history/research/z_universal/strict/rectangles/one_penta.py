"""Reference links for the three one-mark collars with pentagons."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"forced"))
from pent_checks import A, arb, b, c, d, f, s, X, Y, D, J, K, W, z, quad

if not __debug__:
    raise RuntimeError("Use assertions")

def q(word, a, k=1):
    return quad(tuple(180-360//int(j) for j in word), a)[k]

def dot(u,v):
    return sum(a*b for a,b in zip(u,v))

def cross(u,v):
    return tuple(u[j-2]*v[j-1]-u[j-1]*v[j-2] for j in range(3))

half = arb(1)/2

def link(a,t,first=60,last=60):
    # Sectors first,60,60,60,last. Folds a,t immediately after first.
    h, l = half, c(last)
    u = (c(first), -s(first)*c(a), s(first)*s(a))
    v = (arb(1),arb(0),arb(0))
    w = (h,f,arb(0))
    x = (h*h-f*f*c(t),h*f*(1+c(t)),f*s(t))
    p=dot(u,x)
    H=((1-l*l)*(1-h*h)-(p-l*h)**2).sqrt()
    y=tuple(((l-p*h)*i+(h-p*l)*j+H*k)/(1-p*p)
            for i,j,k in zip(u,x,cross(u,x)))
    rays=[u,v,w,x,y]
    for i in range(5):
        for j in (1,2,3):
            assert dot(cross(rays[i-1],rays[i]),rays[(i+j)%5])>0, (a,t,first,last)
    return (A((h*h-dot(w,y))/(f*f)),A((l*h-p)/(s(last)*f)),
            A((l*c(first)-dot(v,y))/(s(last)*s(first))))

def mu(a): return q('4336',a)
def nu(a): return q('4336',a,2)
def tau(a): return q('4335',a)
def g(a): return q('4335',a,2)
def alpha(a): return q('4353',a)
def k(a): return q('5336',a)
def h(a): return q('5336',a,2)
def i(a): return q('5336',a,3)
def ell(a): return q('5363',a)
def inv(a): return q('5633',a,3)
def qe(a): return q('5335',a)
def pe(a): return q('5335',a,3)
def tc(a): return q('5363',a,3)

L=A(1/arb(3).sqrt())
L0=A(-3*b/(2*d*f))

def shared():
    assert L < 54.74 and 55.7 < L0 < 56
    assert J(24.5,24.5)<-half and A((b*b-b)/(d*d))>63
    assert tc(41)<24.5 and inv(41)<24.5 and pe(41)<52
    assert A((b*b+half)/(d*d))<52
    for a in (41,94):
        for e in (24.5,Y):
            assert J(a,e)>half+z(e)
    assert 13<h(0) and 41<X<42 and ell(Y)>21 and W(X,X)>b
    assert 180-A((c(120)-c(60)*c(150))/(f*s(150))) < tau(1)
    for l in range(1,55):
        assert mu(l)<tau(min(l+1,L))

def incompatible(lo,hi,a,t):
    for r in (lo,hi):
        for v in (a,t):
            assert W(r,v)>b and W(v,r)>b

def four():
    assert K(tau(33),mu(33))<-half
    assert mu(36)>20 and tau(36)>38
    incompatible(20,94,38,94)
    assert 48<g(36)<g(L)<66
    assert g(0)>30 and g(33)<47
    j,_,p=link(tau(16.25),mu(16.25))
    assert p<2 and j>19.3 and g(16.25)<35 and k(35)>2
    j,_,p=link(tau(20),mu(20))
    assert p>11 and j<27.6 and g(20)>36 and nu(20)<41.3
    assert nu(16.25)>39.17
    incompatible(39.17,41.3,19.3,27.6)
    assert K(41.3,27.6)<-half
    assert link(g(20),p,108)[-1]<18
    assert tc(36)<18 and k(36)<11 and pe(36)<56
    assert link(tau(23),mu(23))[-1]<21<X
    assert g(23)>38.7 and ell(inv(38.7))>26
    assert link(tau(24.5),mu(24.5))[-1]<26
    assert g(24.5)>39.7 and ell(inv(39.7))>29
    assert g(25.5)>i(24.5) and link(tau(25.5),mu(25.5))[-1]<29
    assert D(48)<29 and D(66)>19 and h(19)>mu(36)
    for l,direction in ((46.7,-1),(46.9,1)):
        j,r,t=link(tau(l),mu(l),last=108)
        assert direction*(t-D(g(l)))>0
        assert 19<j<21 and 27<r<29 and 62<nu(l)<63
        v=link(nu(l),j)[0]
        assert v>58
    incompatible(62,63,19,21)
    assert qe(27)<40 and ell(27)<40

def cases():
    assert alpha(L)>44 and g(L)<66 and mu(10)<62 and alpha(10)>94
    # Long-base flank. The mixed far leg exceeds Y.
    for l in range(10,55):
        assert mu(l)<ell(inv(alpha(min(l+1,L))))
    assert alpha(39)>L0 and mu(39)<17<h(inv(L0))
    # At E monotonicity forces lambda above the allowed range.
    assert mu(47)>qe(alpha(47)) and mu(48)<qe(alpha(48))
    # At C the angle of the parallelogram is pinned.
    for l,sign in ((39.5,1),(39.55,-1)):
        a=alpha(l)
        assert sign*(mu(l)-ell(a))>0
        assert 44<a and tc(a)<9
        q0=h(a)
        r=q('6353',nu(l),-1)
        assert 60<q0<61 and 17<r<18
    incompatible(60,61,17,18)
    assert link(17,60)[0]<47<k(9)
    # Opposite face for lambda >= 45.
    assert 56<g(45) and g(L)<66 and nu(45)>61
    assert inv(56)<11.4 and k(11.4)>X and k(inv(66))<56
    assert ell(inv(56))>42 and ell(56)<56-Y and 66-Y<30
    # The two other cases share the same branch through a G.
    assert g(39.5)>44 and nu(45)<90
    assert mu(39.5)<16.4 and nu(39.5)>56 and alpha(39.5)-Y<18.5
    m,v,g0=link(alpha(45),mu(45),108)
    assert m<8 and K(nu(45),m)<-half
    m,v,g0=link(alpha(41.7),mu(41.7),108)
    j,p,r=link(nu(41.7),m,last=108)
    assert m<3 and v>55 and r<8.12 and p<57
    # Comparison link at nu=56,m=0 is C after splitting a 6.
    assert q('6353',56)<10
    assert q('6353',56,-1)<18 and q('6353',56,2)>51
    assert qe(10)>94
    assert K(16.4,3)<z(14) and K(16.4,18.5)<z(31)
    assert J(14,31)<-half and K(16.4,18.5)<-half
    assert 23<D(57)<D(51)<28
    assert ell(28)>18 and qe(28)>18

if __name__ == '__main__':
    shared()
    four()
    cases()
    print("Single rectangle with one mark and a pentagonal corner checked.")
