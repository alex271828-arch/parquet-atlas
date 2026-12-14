"""Z,Z branch. Transfer on two H links and the fifth corner of their pentagon."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'contraction/further'))
from apex_check import A, c, b, d, u, sn, X, Y, E, link, H, Z, No, transfer
from GG_check import link as diagonal, Rlower

if not __debug__:
    raise RuntimeError("Enable assertions")


def pair(x):
    # J(v,v) in terms of x=cos(v).
    return b/4-d*sn(u)*x-3*b*x*x/4+3*(1-x*x)/4


def rejected(q_degrees):
    # The remaining inputs and outputs are all cosines.
    q = c(q_degrees)
    p, _, _ = diagonal(q,q)
    if p<c(X) or p>c(25):
        return True
    a = (-u/2-3*p/4-b/2)/(-d*sn(u))
    cc = transfer(a)[2]
    if cc<c(22) or cc>1:
        return True
    cc = cc.intersection(c(22).union(A(1)))
    m,j,e = link(q,cc,r=b,w=d)
    if (m>c(A('8.12')) or m<c(A('15.753')) or j<c(22)
            or j>1 or e>c(Y) or e<c(64)):
        return True
    j = j.intersection(c(22).union(A(1)))
    if H(a,j)<-u or j>cc:
        return True
    ep,n,_ = link(a,j,p=b,t=d)
    if ep<c(Y) or pair(ep)<-u or n<c(X) or n>1:
        return True
    # Legs of a possible trapezoid give n_angle=R(e_angle).
    # Otherwise a triangular face needs the mixed-flank test.
    return n>Rlower(e) and (H(e,n)<-u or
                            (H(e,n)>u+Z(e) and not E(e).overlaps(n)))


def cover(lo,hi,depth=38):
    try:
        if rejected(lo.union(hi)):
            return 1
    except No:
        return 1
    except ValueError:
        pass
    if not depth:
        raise ArithmeticError(lo,hi)
    mid = (lo+hi)/2
    return cover(lo,mid,depth-1) + cover(mid,hi,depth-1)


if __name__ == '__main__':
    assert X>A("41.8")
    assert transfer(c(20))[2]<c(22) and transfer(c(20))[4]<c(25)
    print("Z,Z. Certified intervals",cover(A(41),A(61)))
