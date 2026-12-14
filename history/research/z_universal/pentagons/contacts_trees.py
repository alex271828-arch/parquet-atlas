"""Independent counts of contact forests without triple corners.

Series in x (contact cost) and y (number of pentagons) are truncated to
the desired orders. No classification data or geometry input. A tree
edge records either a point contact or a shared side. Its cost is one
or two, respectively. The corresponding sites at a pentagon are a
single corner or a pair of consecutive corners, with no overlaps.
"""
from collections import Counter
from math import comb
from pathlib import Path
from argparse import ArgumentParser
import json

MAX_Q = 20
MAX_P = 12


class Series(Counter):
    def __add__(self, other):
        out = Series(self)
        out.update(other)
        return out

    def __sub__(self, other):
        out = Series(self)
        out.subtract(other)
        return out

    def __mul__(self, other):
        if isinstance(other,int):
            return Series({m:c*other for m,c in self.items()})
        out = Series()
        for (q,n),c in self.items():
            for (r,p),d in other.items():
                if q+r<=MAX_Q and n+p<=MAX_P:
                    out[q+r,n+p]+=c*d
        return out

    def __floordiv__(self, k):
        assert all(c%k==0 for c in self.values())
        return Series({m:c//k for m,c in self.items() if c})

    def repeat(self, k):
        return Series({(q*k,n*k):c for (q,n),c in self.items()
                       if k*q<=MAX_Q and k*n<=MAX_P})


def tree_counts():
    one = Series({(0,0):1})
    x = Series({(1,0):1})
    y = Series({(0,1):1})
    # P,E count planted branches with a parent joined by a point or
    # side, excluding the cost of that joining edge. Prefix M denotes
    # a free corner or a point branch, D a dimer carrying a side branch.
    P = E = p = e = Series()
    for i in range(MAX_P+1):
        M,D = one+x*P, x*x*E
        F = [one,M]
        for k in range(2,6):
            F.append(M*F[-1]+D*F[-2])
        P,E = y*F[4],y*F[3]
        # A reflection of the remaining four slots permits a central
        # dimer. With three slots the middle slot is a monomer.
        p,e = y*(F[2].repeat(2)+x*x*e*M.repeat(2)),y*(one+x*p)*M.repeat(2)
    # Face-rooted trees, modulo five rotations; for reflection the
    # fixed corner is a monomer and the opposite side may be a dimer.
    R = y*(F[5]+D*F[3]+M.repeat(5)*4)//5
    r = (one+x*p)*p
    # Tree dissymmetry, subtracting the directed edge count and adding
    # the undirected edge count. The lower-case series are mirror-fixed.
    U = R-((x*(P*P-P.repeat(2))+x*x*(E*E-E.repeat(2)))//2)
    u = r-((x*(p*p-P.repeat(2))+x*x*(e*e-E.repeat(2)))//2)
    # Unordered components. A mirror-fixed multiset has equal counts
    # of both hands of each asymmetric component.
    def mult(q,n,c):
        assert c>=0
        out = Series(one)
        for j in range(1,MAX_P//n+1):
            if j*q<=MAX_Q:
                out[j*q,j*n]=comb(c+j-1,j)
        return out
    all_maps = fixed = one
    for (q,n),c in U.items():
        d = u[q,n]
        assert 0<=d<=c and (c-d)%2==0
        all_maps = all_maps*mult(q,n,c)
        fixed = fixed*mult(q,n,d)*mult(q*2,n*2,(c-d)//2)
    return all_maps,fixed


def count():
    all_maps,fixed=tree_counts()
    return [dict(V=60-q,oriented=all_maps[q,12],mirror_fixed=fixed[q,12],
                 reflection_classes=(all_maps[q,12]+fixed[q,12])//2)
            for q in range(MAX_Q+1)]


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--compare',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    rows=count()
    if a.compare:
        for c in json.loads(a.compare.read_text())['counts']:
            if c['case']=='P12' and c['V']>=54:
                row=rows[60-c['V']]
                assert row['reflection_classes']==c['no_triple_forest']
                assert row['mirror_fixed']==c['forest_mirror_fixed']
    doc=dict(case='P12, R=0, only contact forests without triple corners',counts=rows)
    print(json.dumps(doc,indent=2))
    if a.output:
        a.output.write_text(json.dumps(doc,indent=2)+'\n')
