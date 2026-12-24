"""Compute a unit-edge SRP volume using its published Atlas coordinate constants."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import permutations

from decimal import Decimal
from flint import arb, ctx, fmpq
import sympy as sp

from srp.coordinates.arithmetic import constant_values, evaluate, symbols_for
from volume_factor import compact_polynomial
from volume_polygon import polygon_volume


PERMUTATIONS = tuple((p, -1 if sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2 else 1)
                     for p in permutations(range(3)))


@lru_cache(maxsize=512)
def oriented_triangles(faces):
    """Orient a closed connected surface consistently, then triangulate its faces."""
    incident = defaultdict(list)
    for i,f in enumerate(faces):
        if len(f)<3 or len(set(f))!=len(f):
            raise ValueError("Invalid face loop")
        for a,b in zip(f,f[1:]+f[:1]):
            incident[min(a,b), max(a,b)].append((i, 1 if a<b else -1))
    graph = defaultdict(list)
    for edge,sides in incident.items():
        if len(sides)!=2:
            raise ValueError(f"Surface is open or nonmanifold at {edge}")
        (i,s),(j,t) = sides
        graph[i].append((j,-s*t))
        graph[j].append((i,-s*t))
    signs = {0:1}
    queue = [0]
    for i in queue:
        for j,relative in graph[i]:
            expected = relative*signs[i]
            if j not in signs:
                signs[j] = expected
                queue.append(j)
            elif signs[j] != expected:
                raise ValueError("Surface is not orientable")
    if len(queue)!=len(faces):
        raise ValueError("Surface has disconnected components")
    return tuple((f[0],f[i],f[i+1],signs[j])
                 for j,f in enumerate(faces) for i in range(1,len(f)-1))


def boundary_expression(shape,body,symbols):
    """Collect the six products in each signed tetrahedral determinant across the boundary."""
    scalar_ids = {}
    magnitudes = []
    @lru_cache(maxsize=None)
    def scalar(text):
        x = sp.sympify(text,locals=symbols)
        if x==0:
            return (0,0)
        sign = -1 if x.could_extract_minus_sign() else 1
        x *= sign
        if x not in scalar_ids:
            scalar_ids[x] = len(magnitudes)
            magnitudes.append(x)
        return (scalar_ids[x],sign)
    rows = [[scalar(x) for x in v["coordinates"]] for v in body["vertices"]]
    coeffs = Counter()
    for a,b,c,face_sign in oriented_triangles(tuple(map(tuple,shape["faces"]))):
        for (i,j,k),sign in PERMUTATIONS:
            (x,s),(y,t),(z,u) = rows[a][i],rows[b][j],rows[c][k]
            if s*t*u:
                coeffs[tuple(sorted((x,y,z)))] += sign*face_sign*s*t*u
    return sp.expand(sum(n*magnitudes[x]*magnitudes[y]*magnitudes[z]
                         for (x,y,z),n in coeffs.items() if n)/6)


def complexity(expr):
    return int(sp.count_ops(expr)),len(str(expr))


def factor_forms(expr):
    """Group repeated products while keeping simple fractions legible."""
    forms = [expr,sp.factor_terms(expr),sp.factor(expr)]
    for x in sorted(expr.free_symbols,key=str):
        collected = sp.collect(expr,x,exact=False)
        forms.extend([collected,sp.factor_terms(collected)])
    return min(forms,key=complexity)


def implicit_simplification(raw,body,symbols):
    # Each polynomial remainder differs by a polynomial combination of the
    # certified zero equations. Each reduction is valid on the isolated root.
    system = next(c for c in body["constants"] if c.get("kind")=="isolated_real_system")
    variables = [symbols[n] for n in system["names"]]
    equations = [sp.sympify(t,locals=symbols) for t in system["equations"]]
    candidates = [factor_forms(raw)]
    # An irrational common factor (e.g. unit conversion) can be taken outside Q[x].
    multiplier,poly = sp.factor_terms(raw).as_independent(*variables,as_Add=False)
    for order in (variables,variables[::-1]):
        for monomials in ("grlex","grevlex"):
            _,r = sp.reduced(poly,equations,*order,order=monomials,domain=sp.QQ)
            candidates.append(factor_forms(multiplier*r))
    return min(candidates,key=complexity)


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


def raw_volume(shape,record):
    body = record["exact_coordinate_display"]
    symbols = symbols_for(body)
    expr = boundary_expression(shape,body,symbols)
    with ctx.workprec(288):
        values = constant_values(body,symbols)
        ball = evaluate(expr,values)
        if ball < 0:
            expr,ball = -expr,-ball
        result = rounded_decimal(ball)
        if abs(float(result)-record["volume"]) > 2e-8:
            raise ArithmeticError(f"{record['identifier']} disagrees with the Atlas numerical volume")
    return expr,result


def volume_for(shape,record,raw=None):
    from volume_simplify import simplify_volume
    body = record["exact_coordinate_display"]
    symbols = symbols_for(body)
    if raw is None:
        expr,numerical = raw_volume(shape,record)
    else:
        expr,numerical = sp.sympify(raw["expression"],locals=symbols),raw["approximate"]
    if body["quality"]=="exact-implicit":
        simple = compact_polynomial(implicit_simplification(expr,body,symbols))
    else:
        simple = polygon_volume(shape,record,body)
        if simple is None:
            simple = compact_polynomial(simplify_volume(expr,body))
        # Exact qqbar equality also checks square-root branches and any
        # denominators introduced to shorten the printed formula.
        if simple != expr and sp.expand(simple-expr)!=0:
            values = constant_values(body,symbols,exact=True)
            if evaluate(simple,values,exact=True)!=evaluate(expr,values,exact=True):
                raise ArithmeticError(f"Invalid simplification for {record['identifier']}")
    if not simple.free_symbols <= set(symbols.values()):
        raise ValueError("Volume uses an undeclared constant")
    with ctx.workprec(288):
        ball = evaluate(simple,constant_values(body,symbols))
        if rounded_decimal(ball)!=numerical:
            raise ArithmeticError("The displayed formula differs from the boundary volume")
    return {"expression":str(simple),"approximate":numerical}
