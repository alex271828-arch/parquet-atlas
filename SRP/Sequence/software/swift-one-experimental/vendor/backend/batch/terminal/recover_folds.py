"""Propose low-degree squared fold cosines in a narrow signed chart rectangle.

A failed proposal has no exclusion force. Only a fully reconstructed metric,
independently bound to the signed frontier, can exhaust a uniqueness bound.
"""
from functools import lru_cache
from fractions import Fraction
from itertools import product
from math import gcd

from fixed_sheet import A, at_fixed_folds
from trivalent_metric import Excluded, Unresolved


@lru_cache(maxsize=128)
def guesses(index, upper, depth, chart):
    width = Fraction(2, 1 << depth)
    lo, hi = width * index - 1, width * (upper + 1) - 1
    if hi-lo > Fraction(1, 1 << 20) or lo <= 0 <= hi:
        return ()
    t = float((lo + hi) / 2)
    x = ((1 - t*t) / (1 + t*t))**2
    # Coefficient and proposal limits bound discovery cost only.
    polynomials = []
    for a in range(65):
        for b in range(1 if a == 0 else -64, 65):
            c = round(-x*(a*x+b))
            if abs(c)>64 or gcd(gcd(a,b),c)!=1:
                continue
            # On [-1,1], |d(cos^2)/dt| <= 8. Roundoff is harmless
            # because this filter only selects candidates for exact testing.
            if abs(x*(a*x+b)+c) <= (2*a+abs(b))*8*float(hi-lo)+1e-12:
                polynomials.append((max(a,abs(b),abs(c)),a,b,c))
    proposed = {}
    for _,a,b,c in sorted(polynomials):
        if a:
            disc = b*b-4*a*c
            if disc < 0:
                continue
            d = A(disc).sqrt()
            roots = [(-b+d)/(2*a),(-b-d)/(2*a)]
        else:
            roots = [A(Fraction(-c,b))]
        for value in roots:
            if value.sign()<0 or (1-value).sign()<0:
                continue
            co = value.sqrt() * (-1 if chart else 1)
            si = (1-value).sqrt() * (-1 if hi<0 else 1)
            param = si/(1+(-co if chart else co))
            if (param-A(lo)).sign()>=0 and (A(hi)-param).sign()>=0:
                proposed[param.text()] = (co,si)
        if len(proposed)>=3:
            break
    return tuple(proposed.values())[:3]


def recover(compiler,cell,word):
    high = cell.get('upper_indices',cell['indices'])
    choices = [guesses(i,j,cell['depth'],chart)
               for i,j,chart in zip(cell['indices'],high,cell['chart'])]
    for angles in product(*choices):
        try:
            status,points = at_fixed_folds(compiler,None,word,angles=angles)
            if status=='metric':
                yield points
        except (ValueError, ZeroDivisionError, Excluded, Unresolved):
            continue
