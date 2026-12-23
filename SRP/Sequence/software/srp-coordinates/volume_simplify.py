"""Short, exactly proved volume expressions in constants of an Atlas realization.

The determinant sum is evaluated in a rational power basis for a number
field. Rational row reduction then seeks short expressions in the original
named coordinates, including quotients by one of these constants. The power
basis is internal and need not be a good generator for the printed formula.
"""
import ast
import ctypes
from functools import lru_cache
from itertools import combinations
from math import lcm
import re

from flint import fmpq, fmpq_mat, fmpq_poly
import sympy as sp

from exact_runtime import A, parse_exact
from shared_constants import _exact_field_polynomial, _field_api, _RationalPolynomial
from simple_scalars import _root_data


ONE = fmpq_poly([1])
X = fmpq_poly([0, 1])


def _rank(e):
    """Prefer fewer printed operations; break ties by length, then spelling."""
    text = str(e).replace(" ", "")
    return (len(text) + 3*int(sp.count_ops(e)) + text.count("sqrt")*3, len(text), text)


def _format_candidates(e):
    """Use rational content, common factors and short rectangular products."""
    e = sp.factor_terms(e)
    yield e
    if len(str(e)) > 1200:
        return
    num, den = sp.fraction(e)
    yield sp.factor(num)/den
    # Complete a bilinear product: A*x*y+B*x+C*y+D.
    if len(num.free_symbols) == 2 and num.is_polynomial():
        x, y = sorted(num.free_symbols, key=str)
        p = sp.Poly(num, x, y)
        if p.degree(x) == p.degree(y) == 1:
            a,b,c,d = (p.coeff_monomial(m) for m in (x*y,x,y,1))
            if a:
                for first, second in (((a*x+c), (y+b/a)), ((x+c/a), (a*y+b))):
                    yield (first*second + d - b*c/a)/den


def _power(a, n):
    if n < 0:
        return A(1)/_power(a, -n)
    if n == 0:
        return A(1)
    result = _power(a*a,n//2) if n > 1 else A(1)
    return result*a if n % 2 else result


@lru_cache(maxsize=4096)
def _syntax(text):
    return ast.parse(text, mode="eval").body


def _qq_eval(tree, vals):
    if isinstance(tree, ast.Constant) and type(tree.value) is int:
        return A(tree.value)
    if isinstance(tree, ast.Name):
        return vals[tree.id]
    if isinstance(tree, ast.UnaryOp) and isinstance(tree.op, ast.USub):
        return -_qq_eval(tree.operand, vals)
    if isinstance(tree, ast.Call) and isinstance(tree.func,ast.Name) and tree.func.id == "sqrt":
        return _qq_eval(tree.args[0], vals).sqrt()
    if isinstance(tree, ast.BinOp):
        x = _qq_eval(tree.left, vals)
        if isinstance(tree.op, ast.Pow):
            return _power(x, int(ast.literal_eval(tree.right)))
        y = _qq_eval(tree.right, vals)
        if isinstance(tree.op, ast.Add): return x+y
        if isinstance(tree.op, ast.Sub): return x-y
        if isinstance(tree.op, ast.Mult): return x*y
        if isinstance(tree.op, ast.Div): return x/y
    raise ValueError("Unsupported Atlas constant definition")


def _constant_keys(body):
    ds = []
    for c in body["constants"]:
        if c.get("kind") in ("root","algebraic_root"):
            coeffs = ", ".join(str(int(a)) for a in c["coefficients"])
            definition = f"PolynomialRootIndexed(List({coeffs}), {c['flint_root_index']})"
        else:
            definition = c['expression']
        ds.append((c["name"], definition))
    return tuple(ds)


@lru_cache(maxsize=4096)
def _value_in_field(g, t):
    if g == t:
        return X
    coeff, _ = _root_data(t)
    deg = len(coeff)-1
    if deg == 1:
        return fmpq_poly([fmpq(-coeff[0],coeff[1])])
    deg_g = len(_root_data(g)[0])-1
    if deg_g % deg:
        return None
    generator, target = parse_exact(g), parse_exact(t)
    exact = _exact_field_polynomial(generator, target)
    if exact is not None:
        return fmpq_poly([fmpq(k.numerator,k.denominator) for k in exact])
    # A poor internal power basis can have large coefficients even when the
    # eventual expression in the displayed constants has tiny coefficients.
    # Widen just the membership proof; the output search stays short.
    if deg_g >= 8:
        backend, init, clear, get_text, express = _field_api()
        buffer = _RationalPolynomial()
        ptr = ctypes.byref(buffer)
        init(ptr)
        try:
            if express(ptr, generator.p, target.p, 192, 0, 64 + 208*deg_g):
                encoded = get_text(ptr)
                try:
                    length, *coefficients = ctypes.string_at(encoded).decode("ascii").split()
                finally:
                    backend.free(encoded)
                if int(length) != len(coefficients):
                    raise ArithmeticError("Malformed FLINT field representation")
                return fmpq_poly([fmpq(c) for c in coefficients])
        finally:
            clear(ptr)
    return None


@lru_cache(maxsize=256)
def _field(definitions):
    vals = {}
    for name, source in definitions:
        if source.startswith("PolynomialRootIndexed"):
            value = parse_exact(source)
        else:
            value = _qq_eval(_syntax(source), vals)
        if value.degree() > 40:
            return None
        vals[name] = value
    if not vals:
        return None
    # Start with an existing constant; combine fields internally only when
    # membership fails. A degree limit bounds costly compositum operations.
    ordered = sorted(vals.values(), key=lambda x:(-x.degree(),len(x.text())))
    generator = ordered[0]
    for _ in range(3):
        g = generator.text()
        elements = {name:_value_in_field(g, a.text()) for name,a in vals.items()}
        bad = next((a for name,a in vals.items() if elements[name] is None), None)
        if bad is None:
            return fmpq_poly(list(_root_data(g)[0])), elements
        if generator.degree() > 16 or bad.degree() > 16:
            return None
        generator = generator + bad
        if generator.degree() > 40:
            return None
    return None


def _evaluate_volume(expr, vals, modulus):
    """The expanded determinant is a polynomial over Q in coordinate names."""
    @lru_cache(maxsize=None)
    def val(t):
        if t.is_Rational:
            return fmpq_poly([fmpq(int(t.p),int(t.q))])
        if t.is_Symbol:
            return vals[str(t)]
        if t.is_Add:
            return sum((val(a) for a in t.args), fmpq_poly())
        if t.is_Mul:
            p = ONE
            for a in t.args:
                p = p*val(a) % modulus
            return p
        if t.is_Pow and t.exp.is_Integer:
            p = val(t.base)
            exp = int(t.exp)
            if exp < 0:
                divisor, p, _ = p.xgcd(modulus)
                if not divisor.is_one():
                    raise ZeroDivisionError
                exp = -exp
            return (p ** exp) % modulus
        raise ValueError("Volume has coefficients outside the named rational basis")
    return val(expr)


def _small_span(basis, targets, degree):
    """Prove each in-span representation, using exact rational RREF."""
    keys = list(basis)
    matrix = fmpq_mat([[p[i] for p in [*basis.values(), *targets]] for i in range(degree)])
    reduced, rank = matrix.rref()
    pivots = []
    j = 0
    for i in range(rank):
        while j < len(keys) and not reduced[i,j]:
            j += 1
        if j == len(keys):
            break
        pivots.append(keys[j])
        j += 1
    for idx in range(len(targets)):
        col = len(keys)+idx
        if any(reduced[i,col] for i in range(len(pivots),rank)):
            continue
        entries = [(keysym, reduced[i,col]) for i,keysym in enumerate(pivots) if reduced[i,col]]
        if len(entries) > 10:
            continue
        denom = lcm(*(int(c.q) for _,c in entries))
        integers = [int(c.p)*(denom//int(c.q)) for _,c in entries]
        if max([denom,*map(abs,integers)]) > 50000:
            continue
        yield idx, denom, tuple((key,i) for (key,_),i in zip(entries,integers))


def _search_field(expr, modulus, vals, sym_by_name, take, positive=True):
    degree = modulus.degree()
    V = _evaluate_volume(expr, vals, modulus)
    if V.degree() <= 0:
        take(sp.Rational(int(V[0].p),int(V[0].q)))
        return
    # Include earlier constants even when they cancel out of the initial
    # symbolic sum: a radius, height, or primitive root may help recover it.
    names = list(vals)[:16]
    symbols = [sym_by_name.get(n,sp.Symbol(n)) for n in names]
    ps = list(zip(symbols,(vals[n] for n in names)))
    terms = {sp.S.One: ONE, **dict(ps)}
    for i,(x,p) in enumerate(ps):
        for y,q in ps[i:]:
            terms[x*y] = p*q % modulus
    for x,p in ps:
        terms[x**3] = (terms[x*x]*p) % modulus

    # Each target is V, V times a nonzero named denominator, or V squared.
    # The final option uses the positivity supplied by the oriented volume.
    targets = [V] + [V*p % modulus for _,p in ps]
    if positive:
        targets.append(V*V % modulus)
    seen = set()
    short = {}
    def span(order):
        ordered = tuple(dict.fromkeys(order))
        if ordered in seen:
            return
        seen.add(ordered)
        basis = {key:terms[key] for key in ordered}
        for k,den,ns in _small_span(basis,targets,degree):
            # Do not repeatedly construct identical SymPy candidates while
            # testing bases that share their first few pivots.
            signature = k,den,frozenset(ns)
            if signature in short:
                continue
            cost = sum(len(str(n))+len(str(s))+1 for s,n in ns) + len(str(den)) + (k!=0)*3
            short[signature] = cost
    base = [sp.S.One]
    span([*base,*symbols,*[k for k in terms if k not in base and k not in symbols]])
    for x in symbols:
        span([*base, x, x*x, x**3])
    for x,y in combinations(symbols[:10],2):
        span([*base, x, y, x*y, x*x, y*y, x**3,y**3])
    for (k,den,ns),_ in sorted(short.items(),key=lambda item:item[1])[:16]:
        numerator = sum((n*s for s,n in ns),sp.S.Zero)
        if positive and k==len(targets)-1:
            take(sp.sqrt(numerator/den))
        else:
            denominator = (symbols[k-1] if k else 1)*den
            for e in _format_candidates(numerator/denominator):
                take(e)


def _layers(expr, body, definitions, symbols):
    """Collect by heights and simplify each signed area in its own field.

    A projected face area can depend on a much smaller field than its
    three-dimensional coordinates. This is particularly helpful for solids
    built from several parallel rings, where heights are the hard part.
    """
    dependencies = {}
    for name,text in definitions:
        dependencies[name] = set() if text.startswith("PolynomialRootIndexed") else {
            t.id for t in ast.walk(_syntax(text)) if isinstance(t, ast.Name) and t.id in symbols}
    axes = set()
    active = {str(s) for s in expr.free_symbols}
    for axis in range(3):
        names = {name for v in body["vertices"] for name in
                 re.findall(r"[A-Za-z][A-Za-z0-9]*", v["coordinates"][axis]) if name in active}
        if not names or len(names)>9 or names == active:
            continue
        heights = tuple(symbols[n] for n in sorted(names))
        if heights in axes:
            continue
        axes.add(heights)
        poly = sp.Poly(expr, *heights)
        if poly.total_degree()!=1:
            continue
        terms = []
        for powers,area in poly.terms():
            choices = [area, sp.factor_terms(area)]
            needed = {str(s) for s in area.free_symbols}
            for name,_ in reversed(definitions):
                if name in needed:
                    needed.update(dependencies[name])
            if needed:
                field = _field(tuple((n,d) for n,d in definitions if n in needed))
                if field:
                    _search_field(area,*field,symbols,choices.append,positive=False)
            coefficient = min(choices,key=_rank)
            terms.append(coefficient*sp.prod(h**n for h,n in zip(heights,powers)))
        yield sp.factor_terms(sum(terms))


def simplify_volume(expression, body):
    """Return a short exact expression in this realization's Atlas constants."""
    expr = sp.sympify(expression)
    best = expr
    key = _rank(best)
    def take(candidate):
        nonlocal best,key
        rank = _rank(candidate)
        if rank < key:
            best, key = candidate, rank
    for candidate in _format_candidates(expr):
        take(candidate)
    if expr.is_Rational or not body["constants"] or body.get("quality") == "exact-implicit":
        return best
    definitions = _constant_keys(body)
    syms = {str(s):s for s in expr.free_symbols}
    syms.update({n:sp.Symbol(n) for n,_ in definitions if n not in syms})
    field = _field(definitions)
    if field:
        modulus, vals = field
        _search_field(expr,modulus,vals,syms,take)
    if len(str(best)) > 40:
        for candidate in _layers(expr,body,definitions,syms):
            take(candidate)
    # Long sums sometimes arise from several height layers multiplying the
    # same area. Try different Horner orderings to expose those factors.
    if 40 < len(str(best)) < 2500:
        numerator, denominator = sp.fraction(sp.factor_terms(best))
        terms = sp.Add.make_args(sp.expand(numerator))
        symbols = sorted(numerator.free_symbols, key=lambda x: (-sum(t.has(x) for t in terms), str(x)))
        if symbols and numerator.is_polynomial(*symbols):
            for first in symbols[:5]:
                order = [first, *(s for s in symbols if s != first)]
                take(sp.factor_terms(sp.horner(numerator,*order))/denominator)
    return best
