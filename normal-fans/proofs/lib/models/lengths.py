"""Closure and side-length equations for the seven geometric constructions."""
from pathlib import Path
from math import lcm
from itertools import accumulate
import json, sys
from fractions import Fraction

from flint import fmpz_poly
here=Path(__file__).resolve().parent
top=here.parent
import metric
# The letter on a dart is the sector ending at that dart. The length
# at position i follows the corner at i on the corresponding planar face.
bases=[
    ((5,30,6,6,30,30,6,6,30),(3,1,2,1,3,1,2,1,3)),
    ((6,6,12,12)*2,(2,1,1,1)*2),
    ((6,6,12,4,4,12),(2,1,1,3,1,1)),
]
def rotate(w):
    for i in range(len(w)):
        yield w[i:]+w[:i]
rows={tuple(x for x,y in t):tuple(y for x,y in t)
      for w,a in bases for p,v in ((w,a),(w[::-1],a[-2::-1]+a[-1:]))
      for t in rotate(tuple(zip(p,v)))}
for w,a in bases:
    for p,v in ((w,a),(w[::-1],a[-2::-1]+a[-1:])):
        assert all(tuple(y for x,y in t)==rows[tuple(x for x,y in t)]
                   for t in rotate(tuple(zip(p,v))))

def equations(c):
    k,n,o=zip(*c)
    r={d:t for t,d in enumerate(i for i,j in enumerate(o) if i<j)}
    for u in metric.cycles(n):
        w=tuple(k[j] for j in u)
        E=[r[min(j,o[j])] for j in u]
        assert len(set(E))==len(E)
        s=lcm(*w)
        walk=list(accumulate(s//j for j in w))
        assert walk[-1]==s
        if w in rows:
            for d,q in zip(E,rows[w]):
                yield {d:1},q
        else:
            assert len(set(w))==1 or set(w)=={3,6}
        root=fmpz_poly.cyclotomic(s)
        values=[(fmpz_poly([0,1])**j)%root for j in walk]
        for i in range(root.degree()):
            yield {d:int(t[i])for d,t in zip(E,values)},0
