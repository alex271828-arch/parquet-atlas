"""No apex opposite a small base when both flanking faces are triangles."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'research/z_universal/contraction/further'))
from apex_check import A, c, b, d, sn, X, Y, transfer, No, u, Z, H, E
from GG_check import link
from m_check import link as link5
from collections import Counter

def K(x,y):
    return (1-3*(x+y+x*y)+6*sn(x)*sn(y))/8

if not __debug__:
    raise RuntimeError

def check(q):
    q=c(q)
    p,_,w=link(q,q)
    if p<c(X):return 'p'
    nu,cc,mu=link(p,p,r=b,w=d)
    if nu<c(Y) or nu>c(A('15.75')) or cc<c(22):return 'nu'
    if not E(nu).overlaps(q):return 'E'
    m,j,e=link(q,cc,r=b,w=d)
    if m<c(A('15.753')) or m>c(A('8.12')):return 'm'
    if not (mu>c(Y) and j>c(13) and e<c(Y)):return None
    if not H(mu,j)>-u:return None
    _,beta,_=link(mu,j,p=b,t=d)
    if not beta>c(20): return None
    if H(e,beta)<-u or H(e,beta)>u+Z(e):return 'G'
    if link(e,beta,p=b,t=d)[0]>c(A('15.75')):return 'next'
    return None

counts=Counter()
def split(lo,hi,dep,fn):
    ret=None
    try:ret=fn(*(A((a+b)/2,(b-a)/2) for a,b in zip(lo,hi)))
    except No:ret='No'
    except ValueError:pass
    if ret:
        counts[ret]+=1
        return
    if dep<=0:raise ArithmeticError((lo,hi))
    t=max(range(len(lo)), key=lambda i:hi[i]-lo[i])
    a=list(lo);b=list(hi)
    a[t]=b[t]=(lo[t]+hi[t])/2
    split(lo,b,dep-1,fn)
    split(a,hi,dep-1,fn)

if __name__=='__main__':
    assert K(c(0),c(30)) > Z(c(A('15.753')))
    assert transfer(c(A('11.3')))[2] < c(42)
    assert transfer(c(A('11.3')))[0] > c(52)
    assert K(c(0),c(33)) > Z(c(28))
    assert transfer(c(28))[0]>c(30)
    split([30,30],[42,52],32,lambda q,r:'p' if link5(c(q),c(r))[0]<c(33) else None)
    print('Q bound',counts,sum(counts.values()));counts.clear()
    split([41],[61],35,check)
    print('E test',counts,sum(counts.values()))
