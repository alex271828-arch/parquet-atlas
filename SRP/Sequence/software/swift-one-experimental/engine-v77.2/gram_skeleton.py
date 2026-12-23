"""Factor low-degree sphere Gram identities before tower substitution.

Patterns identify unknown distances by provenance, never by comparing large
algebraic expressions. Prescribed exact constants are substituted first. Every
factor is retained; no zero factor, denominator, sign, or branch is removed.
"""
from dataclasses import dataclass
from functools import lru_cache
import sympy as S


@dataclass(frozen=True)
class Skeleton:
    unknowns: tuple
    expressions: dict

    def evaluate(self,values,coefficient=lambda x:x):
        memo={};loaded={};symbols={S.Symbol('d'+str(i)):key for i,key in enumerate(self.unknowns)}
        def visit(e):
            if e in memo:return memo[e]
            if not e.free_symbols:value=coefficient(e)
            elif e.is_Symbol:
                key=symbols[e]
                if key not in loaded:
                    datum=values[key];loaded[key]=datum() if callable(datum) else datum
                value=loaded[key]
            elif e.is_Add:
                terms=iter(e.args);value=visit(next(terms))
                for term in terms:value=value+visit(term)
            elif e.is_Mul:
                factors=iter(e.args);value=visit(next(factors))
                for factor in factors:value=value*visit(factor)
            elif e.is_Pow and e.exp.is_Integer and e.exp>=0:value=visit(e.base)**int(e.exp)
            else:raise ValueError('Skeleton is not a polynomial with exact coefficients')
            memo[e]=value;return value
        return {name:visit(expression)for name,expression in self.expressions.items()}

    def encode(self):
        return dict(unknowns=[repr(k)for k in self.unknowns],expressions={k:S.sstr(v)for k,v in self.expressions.items()})


@lru_cache(maxsize=512)
def _expressions(pattern):
    args=[S.Symbol('d'+str(value))if kind=='unknown' else value for kind,value in pattern]
    U,V,W,ra,rb,rc=args;uw=(U+V-W)/2;ub=(ra-rb+U)/2;wc=(ra-rc+V)/2
    G=U*V-uw*uw
    expressions=dict(G=G,H=ra*G-(V*ub*ub-2*uw*ub*wc+U*wc*wc),
                     fu=V*ub-uw*wc,fv=U*wc-uw*ub,ra=ra)
    return {name:S.factor(S.expand(value),extension=True)for name,value in expressions.items()}


def compile_sphere(pattern):
    """Six tokens: U,V,W,ra,rb,rc; each ('constant',exact) or ('unknown',id)."""
    if len(pattern)!=6:raise ValueError('Six squared-distance operands required')
    identities=[];canonical=[]
    for kind,value in pattern:
        if kind=='constant':
            value=S.sympify(value)
            if value.has(S.Float)or value.free_symbols or value.is_algebraic is not True or value.is_real is not True:
                raise ValueError('Prescribed constants must be exact real algebraic numbers')
            canonical.append((kind,value))
        elif kind=='unknown':
            hash(value)
            if value not in identities:identities.append(value)
            canonical.append((kind,identities.index(value)))
        else:raise ValueError('Unknown operand kind')
    return Skeleton(tuple(identities),dict(_expressions(tuple(canonical))))
