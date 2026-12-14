"""Middle crease near a small fold cannot end at an apex. All inputs are degrees."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'research/z_universal/contraction/further'))
from apex_check import A, c, b, d, sn, link, X, Y, transfer, No, u, Z, H
from GG_check import link as diag
from collections import Counter

def K(x,y):
    return (1-3*(x+y+x*y)+6*sn(x)*sn(y))/8

if not __debug__:
    raise RuntimeError

ymx=c(A('15.753'))
ymn=c(A('15.75'))
emin=c(A('8.12'))

def check(a,j,k):
    a,j,k=map(c,(a,j,k))
    if K(a,j) > Z(ymx) or K(a,k)<-u or K(k,j)>Z(c(64)): return 'K'
    if diag(a,k)[1]<c(61):return 't'
    mm,be,ee=diag(k,j,r=b,w=d)
    if mm<ymx or mm>emin:return 'mprime'
    if be<c(22) or be>1:return 'beta'
    q,e,m=diag(a,j,q=b,v=d)
    if m<ymx or m>emin or e>c(37) or e<c(64):return 'A'
    if H(e,be)<-u or H(e,be)>u+Z(e):return 'G'
    if diag(e,be,p=b,t=d)[0]>ymn:return 'next'
    return None

counts=Counter()
def split(lo,hi,dep):
    ret=None
    try:ret=check(*(A((a+b)/2,(b-a)/2) for a,b in zip(lo,hi)))
    except No:ret='No'
    except ValueError:pass
    if ret:
        counts[ret]+=1
        return
    if dep<=0:raise ArithmeticError((lo,hi))
    t=max(range(3), key=lambda i:hi[i]-lo[i])
    a=list(lo);b=list(hi)
    a[t]=b[t]=(lo[t]+hi[t])/2
    split(lo,b,dep-1)
    split(a,hi,dep-1)

if __name__=='__main__':
    assert K(c(47),c(22)) < -u
    assert K(c(9),c(61)) < -u
    assert K(c(9),c(13)) > Z(ymx)
    assert transfer(emin)[0]>c(61)
    split([9,0,47],[22,13,61],54)
    print(counts,sum(counts.values()))
