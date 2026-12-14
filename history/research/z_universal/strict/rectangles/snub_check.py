"""Interval checks for the two reference links in snub.tex. No catalogue."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'roofs'))
from upper_check import A, c, dot, cross, frame, remaining, root, quad, K, u


def link(fold, sector):
    """Input and output folds are represented by cosines."""
    rays = frame(fold, sector, fold)
    a, z = rays[0], rays[3]
    t = dot(a,z)
    height = root((1-u/(1+t))/(1-t*t))
    w = tuple(u*(i+j)/(1+t)+height*k for i,j,k in zip(a,z,cross(a,z)))
    rays += (w,)
    for i in range(5):
        normal = cross(rays[i-1], rays[i])
        for k in (1,2,3):
            assert dot(normal, rays[(i+k)%5]) > 0
    p, _, q = remaining(fold,sector,fold,60)
    return p, q


def check(a):
    q, m = link(c(a),90)
    v, h = link(q,60)
    assert c(36)<q<c(35) and c(16)<m<c(15) and c(67)<v<c(64)
    return h-m


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    lo, hi = A('34.55'), A('34.56')
    assert check(lo)<0 and check(hi)>0
    check(lo.union(hi))
    H = lambda t:quad((108,60,60,120),t)
    assert H(A('8.12'))[2]>16
    assert H(20)[1]<35 and H(20)[2]<35
    assert K(16,36)<-u
    print("Both reference links and the exclusion inequalities verified.")
