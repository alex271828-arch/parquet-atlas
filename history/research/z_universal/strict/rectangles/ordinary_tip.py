"""Outward endpoint comparisons for the last ordinary tip, in degrees."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"forced"))
from pent_checks import A, K, W, X, Y, Z3, arb, b, c, f, s
from unmarked_z import Q, cross, dot

if not __debug__:
    raise RuntimeError('Run with assertions enabled')
u = arb(1)/2
F = arb
rlo, rhi = F('6.9'), F('24.4')


def theta(l):
    return Q("4354", l)


def hc(l, q):
    return f*(s(l)*s(q)-c(l)*(1+c(q))/2)


def wc(r):
    # At the ordinary tip with three consecutive acute angles.
    D = A(K(r, r))
    def angle(i, j, k):
        return A((c(k)-c(i)*c(j))/(s(i)*s(j)))
    sector = angle(60, D, A(Z3(r)))
    return (180-sector-angle(108, D, 60),
            180-sector-angle(60, D, 108))


def m_from(l, r):
    # K(m,r)=-x, on the increasing branch.
    p = 3*(1+c(r))
    q = 6*s(r)
    norm = (p*p+q*q).sqrt()
    return A((1-3*c(r)+8*f*c(l))/norm)-A(p/norm)


def c_end(l):
    q = Q("5363", theta(l))
    r = A((1-4*hc(l, q))/3)
    return r, m_from(l, r)


def supported(first, a, q, last=60):
    # Sectors first, 60, 60, 60, last. Fold a between first and second.
    w = (c(first), -s(first)*c(a), s(first)*s(a))
    x = (F(1), F(0), F(0))
    y = (u, f, F(0))
    z = (Z3(q), u*f*(1+c(q)), f*s(q))
    t, b0 = dot(w,z), c(last)
    v = ((1-b0*b0)*(1-u*u)-(t-u*b0)**2).sqrt()
    end = tuple(((b0-u*t)*i+(u-b0*t)*j+v*k)/(1-t*t)
                for i,j,k in zip(w,z,cross(w,z)))
    rays = (w,x,y,z,end)
    for i in range(5):
        for j in (1,2,3):
            assert dot(cross(rays[i-1],rays[i]),rays[(i+j)%5]) > 0
    return dot(y,end)


def reference():
    # Comparison G with the given mixed and adjacent off-pentagon folds.
    l, r = F("18.66"), F("26.93")
    assert (u*u-supported(108,l,r))/(f*f) > c(16)
    assert theta(31) > l and Q("4336",31)>r>Q("5336",theta(31))


def bounds():
    assert K(rlo,rlo)<c(168)
    assert W(rhi,rhi)>b and W(94,94)>b
    assert K(29,16)<-f*c(26)
    # Upper bound for r at the C end from q<=ell(theta).
    assert hc(F('29.52'), Q('5363', theta(F('29.52')))) > Z3(rhi)
    assert Q("5363",theta(F('29.52')),-1) < Y
    assert K(41,rlo)>-f*c(F("29.52")) and 41<X
    assert K(23,rhi)<-f*c(F('29.5'))
    for i in range(260,295):
        lo,hi=F(i)/10,F(i+1)/10
        cap=hc(hi, Q("5363",theta(hi)))
        assert cap < -u or K(23,A((1-4*cap)/3)) < -f*c(lo)
    assert K(F('42.1'),rlo)>-f*c(31) and K(F('42.1'),16)<-u
    reference()
    for i in range(31,37):
        hi = min(F(i+1), F("36.4"))
        hmax = Q('5363',theta(i),2)
        mmax = m_from(hi,rlo)
        assert K(hmax,rhi)<-f*c(i) and mmax<47
        assert K(mmax,hmax)<-u
    assert Q('5363',theta(26),2)<27<X
    assert Q('5336',22,-1)>41>Y
    for w in ('5363','5335'):
        assert Q(w, Y) < 22
    assert Q("5363",F("26.7")) < 29
    a,v = wc(16)
    assert F("26.7") < a < Y and 0 < v < 16
    assert W(24,24)<b and Q("5336",20)<24
    l,h=F('27.95'),F(28)
    r1,m1=c_end(l)
    r2,m2=c_end(h)
    j1,v1=wc(r1)
    j2,v2=wc(r2)
    for val, lower in ((r1,1676), (m1,2964), (Q('5363',j1),2909),
                       (r2,1705), (m2,2938), (Q('5363',j2),2945)):
        assert lower < 100*val < lower+1
    assert 16 < r1 < r2 < 18 and 20 < j2 < j1 < Y
    assert Q('5363',j1)<m1<30 and Q('5363',j2)>m2
    assert Q('3365',v1)>30
    for a0 in (l,h):
        supported(90, a0, Q("5363", theta(a0)))
    for t0 in (16, r1, r2):
        supported(60,t0,t0,108)


if __name__ == "__main__":
    bounds()
    print("The remaining ordinary triangle tip comparisons passed.")
