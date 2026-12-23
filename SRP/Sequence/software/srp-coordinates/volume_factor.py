"""Shorten a sum of volume monomials by extracting common linear factors."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import gcd

import sympy as sp


def compact_polynomial(expr):
    """Return a shorter factored expression after checking its polynomial identity.

    The determinant formula is typically cubic. Besides a single variable, a
    group of terms often shares the same difference of two coordinates. For
    example, ax-ay+bx-by can be written as (a+b)(x-y). Search for repeated
    binomials by matching terms that have the same remaining monomial.
    """
    expr = sp.sympify(expr)
    if len(str(expr)) < 60 or len(expr.free_symbols) < 3:
        return expr
    numerator, denominator = sp.fraction(sp.factor_terms(expr))
    symbols = tuple(sorted(numerator.free_symbols, key=str))
    if not symbols:
        return expr
    try:
        poly = sp.Poly(numerator, *symbols, domain=sp.QQ)
    except (sp.PolynomialError, sp.CoercionFailed):
        return expr
    if poly.total_degree() > 6 or not 5 <= len(poly.terms()) <= 160:
        return expr
    den, poly = poly.clear_denoms(convert=True)
    denominator *= den
    # A monomial is a sorted tuple of variable indices, repeated for powers.
    def key(items):
        return tuple(sorted(items))
    terms = key((tuple(i for i, power in enumerate(exponents) for _ in range(power)), int(c))
                for exponents, c in poly.terms())

    @lru_cache(None)
    def plain(ts):
        return sp.Add(*(c * sp.Mul(*(symbols[i] for i in m)) for m, c in ts))

    @lru_cache(None)
    def cost(e):
        text = str(e).replace(" ", "")
        return len(text) + 3*int(sp.count_ops(e)), len(text)

    def splits(ts):
        by_residual = defaultdict(list)
        singles = defaultdict(list)
        for m,c in ts:
            by_residual[m].append((-1,m,c))  # removing the constant factor 1
            for i in sorted(set(m)):
                j = m.index(i)
                residual = m[:j] + m[j+1:]
                by_residual[residual].append((i,m,c))
                singles[i].append((m,residual,c))
        possible = []
        for i,matches in singles.items():
            if len(matches) >= 2:
                covered = {m for m,_,_ in matches}
                q = key((r,c) for _,r,c in matches)
                possible.append((len(matches)-1, symbols[i], q,
                                 tuple(item for item in ts if item[0] not in covered)))
        pairs = defaultdict(list)
        for residual, factors in by_residual.items():
            for (i,m,c),(j,n,d) in combinations(sorted(factors),2):
                scale = gcd(c,d) * (-1 if c < 0 else 1)
                a, b = c//scale, d//scale
                if max(abs(a),abs(b)) <= 6:
                    pairs[i,a,j,b].append((m,n,residual,scale))
        for (i,a,j,b), matches in pairs.items():
            if len(matches) < 2:
                continue
            covered, quot = set(), []
            for m,n,residual,scale in matches:
                if m not in covered and n not in covered:
                    covered.update((m,n))
                    quot.append((residual,scale))
            if len(quot) >= 2:
                f = a*(1 if i == -1 else symbols[i]) + b*symbols[j]
                possible.append((3*(len(quot)-1), f, key(quot),
                                 tuple(item for item in ts if item[0] not in covered)))
        # Branch on a few promising ways of factoring the large polynomial;
        # use a greedy linear-factor choice for its small subpolynomials.
        return sorted(possible, key=lambda t: -t[0])

    @lru_cache(None)
    def search(ts, depth):
        base = sp.factor_terms(plain(ts))
        if len(ts) < 3:
            return base
        best = base
        candidates = splits(ts)
        width = (5,3,2)[depth] if depth < 3 else 1
        for _,factor,q,r in candidates[:width]:
            ans = factor*search(q,min(3,depth+1)) + search(r,min(3,depth+1))
            for v in (ans, sp.factor_terms(ans)):
                if cost(v) < cost(best):
                    best = v
        return best

    value = search(terms,0)/denominator
    result = min((value, sp.factor_terms(value)), key=cost)
    if cost(result) >= cost(expr) or cost(result)[1] >= cost(expr)[1]:
        return expr
    if sp.expand(result*denominator-expr*denominator) != 0:
        raise ArithmeticError("Volume factorization failed its polynomial identity check")
    return result
