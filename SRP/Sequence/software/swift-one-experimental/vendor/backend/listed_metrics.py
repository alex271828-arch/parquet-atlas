"""Compare exact labeled metrics emitted in FLINT and SMT root conventions."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd, lcm
import re


def primitive(coefficients):
    den=lcm(*(x.denominator for x in coefficients))
    ints=[int(x*den) for x in coefficients]
    divisor=gcd(*ints)*(1 if ints[-1]>0 else -1)
    return tuple(x//divisor for x in ints)


@lru_cache(maxsize=4096)
def real_root_count(coeff):
    import sympy as sp
    return int(sp.Poly(list(reversed(coeff)),sp.Symbol('x')).count_roots(-sp.oo,sp.oo))


@lru_cache(maxsize=32768)
def scalar(text):
    match=re.fullmatch(r'PolynomialRootIndexed\(List\(([-\d, ]+)\), (\d+)\)',text)
    if match:
        coeff=primitive([Fraction(x.strip()) for x in match[1].split(',')])
        # qqbar indexes real roots first in decreasing order; root-obj
        # uses one-based increasing real-root order.
        index=real_root_count(coeff)-int(match[2])+1
        if not 1<=index<=real_root_count(coeff):raise ValueError('Expected a real FLINT root')
        return coeff,index
    from fold_exact import algebraic_value,z
    x=algebraic_value(text)
    if z.is_rational_value(x):
        q=x.as_fraction()
        return (-q.numerator,q.denominator),1
    return primitive([Fraction(c.as_fraction()) for c in x.poly()]),x.index()


def metric(row,n):
    values=row['squared_distances_exact']
    order=row.get('vertex_order',list(range(n)))
    if len(order)!=n or set(order)!=set(range(n)):raise ValueError('Incorrect metric labels')
    if values and isinstance(values[0],list):
        if len(values)!=n or any(len(r)!=n for r in values):raise ValueError('Incorrect metric matrix')
        values=[values[i][j] for i,j in combinations(range(n),2)]
    if len(values)!=n*(n-1)//2:raise ValueError('Incorrect metric distance count')
    table={tuple(sorted(pair)):scalar(x) for pair,x in zip(combinations(order,2),values)}
    return tuple(table[p] for p in combinations(range(n),2))


def reconcile(reports,winner,n):
    """The longest single list suffices only if it contains every other's bodies."""
    positive={k:r['realizations'] for k,r in reports.items() if r.get('realizations')}
    if winner:
        bodies=reports[winner]['realizations']
        if not bodies and positive:raise ArithmeticError('Complete absence conflicts with an admissible realization')
        if any(r.get('complete') and len(r['realizations'])!=len(bodies) for r in reports.values()):
            raise ArithmeticError('Complete realization counts disagree')
        if len(positive)>1:
            accepted={metric(row,n) for row in bodies}
            if len(accepted)!=len(bodies) or any(metric(r,n) not in accepted for rows in positive.values() for r in rows):
                raise ArithmeticError('Labeled metric lists disagree')
        return bodies
    if len(positive)<=1:return next(iter(positive.values()),[])
    merged={}
    for bodies in positive.values():
        for row in bodies:merged.setdefault(metric(row,n),row)
    return [dict(row,id=i+1) for i,row in enumerate(merged.values())]
