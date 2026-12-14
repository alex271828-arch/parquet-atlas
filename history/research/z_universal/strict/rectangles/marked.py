"""Arb interval certificate for marked.tex. No catalogue input."""
from pathlib import Path
import sys
from collections import Counter
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "forced"))
from pent_checks import A, Y, J, D, arb, b, c, d, f, s, z, quad

if not __debug__:
    raise RuntimeError("Enable assertions")
u = arb(1)/2
g0 = arb('31.715')

def Q(word, t, i=1):
    return quad(tuple(180 - 360 // int(j) for j in word), t)[i]

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cross(x,y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))

class Impossible(Exception):
    pass

def root(t):
    if t < 0:
        raise Impossible
    if t > 0:
        return t.sqrt()
    return t.upper().sqrt()*arb('0.5', '0.5')

def five(l,r,first=True):
    # First three sectors end in two 3s. Sectors are 53333 or 33335.
    # Inputs and outputs are cosines of folds in boundary order.
    g,h,gg,hh=(b,d,u,f) if first else (u,f,b,d)
    w=(g,-h*l,h*root(1-l*l))
    x=(arb(1),arb(0),arb(0))
    y=(u,f,arb(0))
    z0=(u*u-f*f*r,u*f*(1+r),f*root(1-r*r))
    m=dot(w,z0)
    hgt=root(hh*hh*f*f-(m-u*gg)**2)
    last=tuple(((gg-u*m)*i+(u-gg*m)*j+hgt*k)/(1-m*m)
               for i,j,k in zip(w,z0,cross(w,z0)))
    if dot(cross(y,z0),last)<0 or dot(cross(last,w),x)<0:
        raise Impossible
    return ((u*u-dot(y,last))/(f*f), (u*gg-m)/(f*hh),
            (gg*g-dot(last,x))/(hh*h))

def check_constants():
    # Values from the ordinary corners to the far end of a marked leg.
    assert Q('4336',26,2) > 45
    assert Q('5363',Q('4354',26),2) < 27
    th=Q('4354',g0)
    assert Q('4336',g0)>Q('5336',th)
    assert Q('5363',th,-1)>arb('33.23')
    assert J(th,arb('33.23')) < -u
    assert Q('5336',th,-1)>42
    for w in ['5363','5353','5633']:
        assert Q(w,42,-1)<arb('33.2')
    assert Q('6353',45,-1)<22 and Q('6353',22,-1)>27
    # Non-D continuations at a pentagon edge with incoming fold >41.
    for w in ['5363','5633']:
        assert Q(w,41,-1)<arb('23.5')
    for m in [41,94]:
        for r in [arb('23.5'),Y]:
            assert J(m,r)>u+z(r)
    assert J(arb('23.5'),arb('23.5')) < -u
    assert Q('5335',41,-1)<52
    assert A((b*b+u)/(d*d))<52<A((b*b-b)/(d*d))
    assert A(-3*b/(2*d*f))>41
    for w in ['5335','5363']:
        assert Q(w,arb('34.1'))>21
    assert D(41)<arb('34.1')
    assert Q('5336',31)<13 and Q('5363',32)>14 and Q('5335',32)>14
    assert D(62)>0
    assert Q('4336',26)>Q('5363',Q('4354',26))
    assert Q('4336',32)<Q('5336',Q('4354',32))

def branch(l,r):
    # Work in the single parameter lambda. Monotone transfers enclose
    # the input angles for the two five-ray links.
    t = Q('4354',l).union(Q('4354',r))
    q = Q('4336',l).union(Q('4336',r))
    a = Q('4336',l,2).union(Q('4336',r,2))
    if q > Q('5363',Q('4354',r)):
        return 'C bound'
    if q < Q('5336',Q('4354',l)):
        return 'H bound'
    m,h,g = five(c(t),c(q))
    if l>=g0 and g<c(42):
        return 'central pentagon'
    # At the long base, an apex would require K(a,m)>-1/2.
    if not (1-3*(c(a)+m+c(a)*m)+6*s(a)*root(1-m*m) < -4):
        return
    j,p,_ = five(c(a),m,False)
    if not (c(62)<p<c(41) and j>c(21)):
        return
    e = D(A(p))
    if not (Q('5336',e,2)>A(h)):
        return
    # W and N must be triangles. Compare the fold on nk from k and n.
    hk,i,_=five(c(e),j)
    if not hk.overlaps(h):
        return 'nk mismatch'
    if not (l>arb('28.69') and r<arb('28.70') and
            c(32)<g<c(31) and c(14)<i<c(13)):
        return
    # The fold on the other side at the middle pentagon's last vertex.
    _,_,other=five(g,i)
    if other>c(23):
        return 'last pentagon fold'

def split(l,r,depth=0):
    try:
        out=branch(l,r)
        if out:
            return Counter({out:1})
    except Impossible:
        return Counter({'invalid link':1})
    if depth>=38:
        raise ArithmeticError((l,r))
    mid=(l+r)/2
    return split(l,mid,depth+1)+split(mid,r,depth+1)

if __name__=="__main__":
    check_constants()
    print(split(arb(26),arb(32)))
