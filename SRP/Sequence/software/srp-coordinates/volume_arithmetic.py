"""Evaluate volume expressions in exact algebraic numbers or enclosing real balls."""
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache

from flint import arb, arb_mat, ctx, fmpq
import mpmath as mp
import sympy as sp

from exact_runtime import A, parse_exact
from recover_parameters import _polynomials


def symbols_for(body):
    names = [name for c in body["constants"] for name in (c["names"] if "names" in c else [c["name"]])]
    return {name:sp.Symbol(name) for name in names}


def _power(value,n,one):
    if n < 0:
        return one/_power(value,-n,one)
    result = one
    while n:
        if n % 2:
            result *= value
        n //= 2
        if n:
            value *= value
    return result


def evaluate(expr, values, exact=False):
    """Evaluate the rational operations, integer powers and real square roots in Atlas formulas."""
    def rational(n,d=1):
        return A(Fraction(n,d)) if exact else arb(fmpq(n,d))

    @lru_cache(maxsize=None)
    def ev(e):
        if e.is_Rational:
            return rational(int(e.p),int(e.q))
        if e.is_Symbol:
            return values[str(e)]
        if e.is_Add:
            return sum((ev(a) for a in e.args),rational(0))
        if e.is_Mul:
            value = rational(1)
            for a in e.args:
                value = value*ev(a)
            return value
        if e.is_Pow and e.exp.is_Rational and e.exp.q in (1,2):
            base = ev(e.base)
            return _power(base.sqrt() if e.exp.q==2 else base, int(e.exp.p), rational(1))
        raise ValueError(f"Unsupported volume expression {e}")
    return ev(expr)


@lru_cache(maxsize=512)
def _root_ball(coefficients,interval,precision):
    poly = sp.Poly.from_list(coefficients[::-1],sp.Symbol("x"))
    lo,hi = poly.refine_root(*map(sp.Rational,interval),eps=sp.Rational(1,2**precision))
    return arb(fmpq(int(lo.p),int(lo.q))).union(arb(fmpq(int(hi.p),int(hi.q))))


def _box_parameters(c):
    # Approximate the zero, then use a Krawczyk inclusion test to put the exact
    # root in a narrow box inside the original, independently isolated box.
    names = c["names"]
    f,jac = _polynomials(tuple(names),tuple(c["equations"]))
    centers = list(map(Fraction,c["center"]))
    with mp.workdps(92):
        values = mp.matrix([mp.mpf(v.numerator)/v.denominator for v in centers])
        for _ in range(12):
            delta = mp.lu_solve(mp.matrix(jac(*values)),mp.matrix(f(*values)))
            values -= delta
            if mp.norm(delta,'inf') < mp.mpf('1e-83'):
                break
        mid = [arb(mp.nstr(x,85)) for x in values]
    radius = arb(fmpq(1,10**59))
    box = [x+arb(0,radius) for x in mid]
    parent_radius = arb(fmpq(c["radius"]))
    if not all(abs(b-arb(fmpq(str(origin)))) < parent_radius for b,origin in zip(box,centers)):
        raise ArithmeticError("Refined parameter box lies outside its certificate")
    n = len(names)
    preconditioner = arb_mat(jac(*mid)).inv().mid()
    identity = arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
    error = identity-preconditioner*arb_mat(jac(*box))
    correction = preconditioner*arb_mat([[y] for y in f(*mid)])
    for i in range(n):
        norm = sum(abs(error[i,j]) for j in range(n))
        if not (norm < 1 and abs(correction[i,0])+norm*radius < radius):
            raise ArithmeticError("Could not certify the narrow parameter box")
    return dict(zip(names,box))


def constant_values(body, symbols, exact=False):
    values = {}
    for c in body["constants"]:
        kind = c.get("kind")
        if kind == "isolated_real_system":
            if exact:
                raise ValueError("Jointly isolated parameters have no individual root encoding")
            values.update(_box_parameters(c))
        elif kind in ("root","algebraic_root"):
            coeffs = tuple(map(int,c["coefficients"]))
            if exact:
                encoded = ", ".join(map(str,coeffs))
                v = parse_exact(f"PolynomialRootIndexed(List({encoded}), {c['flint_root_index']})")
            else:
                v = _root_ball(coeffs,tuple(c["isolating_interval"]),ctx.prec)
            values[c["name"]] = v
        else:
            values[c["name"]] = evaluate(sp.sympify(c["expression"],locals=symbols),values,exact)
    return values


def rounded_decimal(ball,digits=20):
    """Require the full enclosing interval to round to the same decimal."""
    if not ball > 0:
        raise ArithmeticError("Could not certify a positive volume")
    exponent = Decimal(ball.mid().str(digits+5,radius=False)).adjusted()
    places = digits-1-exponent
    scale = fmpq(10)**places
    nearest = (ball*arb(scale)+arb(fmpq(1,2))).floor().unique_fmpz()
    if nearest is None:
        raise ArithmeticError("Insufficient precision for the printed volume")
    return format(Decimal(int(nearest)).scaleb(-places), "f")
