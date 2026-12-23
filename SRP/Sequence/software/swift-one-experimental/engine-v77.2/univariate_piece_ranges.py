"""Outward univariate ranges for fixed-circle -> proper-star -> panel blocks.

Polynomial coefficients are outward Arb enclosures. The common circle factor
is cancelled algebraically in the proper-star expression before evaluation.
Range contraction uses exact derivative identities, never sampled derivatives.
"""
from math import comb
from collections import OrderedDict
from flint import arb,ctx


def padd(a, b):
    out = [arb(0) for _ in range(max(len(a), len(b)))]
    for i, v in enumerate(a): out[i] += v
    for i, v in enumerate(b): out[i] += v
    return out


def pscale(a, c): return [v*c for v in a]


def pmul(a, b):
    out = [arb(0) for _ in range(len(a)+len(b)-1)]
    for i, x in enumerate(a):
        for j, y in enumerate(b): out[i+j] += x*y
    return out


def pder(a): return [i*a[i] for i in range(1, len(a))] or [arb(0)]


def peval(a, t):
    out = arb(0)
    for c in reversed(a): out = out*t+c
    return out


def hull(values):
    values = iter(values); out = next(values)
    for value in values: out = out.union(value)
    return out


def square_range(value):
    lo,hi=value.abs_lower(),value.abs_upper()
    return (lo*lo).union(hi*hi)


def power_range(value, degree):
    lo,hi=(value.abs_lower(),value.abs_upper())if degree%2==0 else(value.lower(),value.upper())
    lower=upper=arb(1)
    for _ in range(degree):lower*=lo;upper*=hi
    return lower.union(upper)


def prange(a, t):
    """Intersect Horner and Bernstein hulls of a polynomial on a real ball."""
    natural = peval(a, t)
    if len(a) <= 2: return natural
    # Repeated occurrences in an even power must share their sign. This
    # simple bound in particular proves 1+t^2 positive on the full chart.
    powers = [arb(1),t]
    for degree in range(2,len(a)): powers.append(power_range(t,degree))
    natural = natural.intersection(sum((c*x for c,x in zip(a,powers)),arb(0)))
    n = len(a)-1; lo = t.lower(); width = t.upper()-lo
    lopowers = [arb(1)]; wpowers = [arb(1)]
    for _ in range(n):
        lopowers.append(lopowers[-1]*lo); wpowers.append(wpowers[-1]*width)
    power = [sum((a[k]*comb(k,j)*lopowers[k-j] for k in range(j,n+1)),arb(0))*wpowers[j] for j in range(n+1)]
    bernstein = [sum((power[j]*comb(k,j)/comb(n,j) for j in range(k+1)),arb(0)) for k in range(n+1)]
    return natural.intersection(hull(bernstein))


class RationalRange:
    def __init__(self, numerator, denominator):
        self.p = numerator; self.q = denominator
        self.derivative_numerator = padd(pmul(pder(numerator),denominator),pscale(pmul(numerator,pder(denominator)),-1))

    def point(self, t): return peval(self.p,t)/peval(self.q,t)

    def range(self, t):
        den = prange(self.q,t)
        if den.contains(0): return None
        natural = prange(self.p,t)/den
        den_squared = square_range(den)
        if den_squared.contains(0): return natural
        derivative = prange(self.derivative_numerator,t)/den_squared
        if derivative > 0 or derivative < 0:
            return natural.intersection(self.point(t.lower()).union(self.point(t.upper())))
        midpoint = t.mid()
        centered = self.point(midpoint)+(t-midpoint)*derivative
        return natural.intersection(centered)


class FixedCirclePiece:
    """Compile one fixed circle, one opposite-ray star, and its affine panel.

    circle=(moving_vertex, fixed_edge_a, fixed_edge_b), star keys are center,
    target, other, a, b as in the finite construction metadata. Exactly one of
    star a,b is the circle vertex; the other and center/other are fixed.
    panel_coefficients are triples (1-x-y,x,y) for three supplied anchors.
    """
    def __init__(self, fixed, circle, star, panel_vertices, panel_anchors,
                 panel_coefficients, star_numerator, chart):
        self._cache=OrderedDict()
        moving, edge_a, edge_b = circle
        center, target, other = (star[k] for k in ('center','target','other'))
        paired = star['b'] if star['a']==moving else star['a']
        assert moving in (star['a'],star['b']) and paired in fixed
        assert all(v in fixed for v in (center,other,edge_a,edge_b))
        z = (arb(0),arb(0),arb(1)); h = arb(3).sqrt()/2
        edge = tuple(fixed[edge_b][i]-fixed[edge_a][i] for i in range(3))
        radial = (-edge[1],edge[0],arb(0))
        midpoint = tuple((fixed[edge_a][i]+fixed[edge_b][i])/2 for i in range(3))
        circle_den = [arb(1),arb(0),arb(1)]
        circle_num = [[midpoint[i]+chart*h*radial[i],2*chart*h*z[i],midpoint[i]-chart*h*radial[i]] for i in range(3)]
        fixed_ray = tuple(fixed[paired][i]-fixed[center][i] for i in range(3))
        # Q=2+2 dot(circle-center,paired-center)=star_den/(1+t^2).
        star_den = pscale(circle_den,2)
        for i in range(3):
            ray_num = padd(circle_num[i],pscale(circle_den,-fixed[center][i]))
            star_den = padd(star_den,pscale(ray_num,2*fixed_ray[i]))
        star_num = []
        for i in range(3):
            sum_num = padd(circle_num[i],pscale(circle_den,fixed[paired][i]-2*fixed[center][i]))
            star_num.append(padd(pscale(star_den,2*fixed[center][i]-fixed[other][i]),pscale(sum_num,star_numerator)))
        self.coordinates = {moving:[RationalRange(p,circle_den) for p in circle_num],
                            target:[RationalRange(p,star_den) for p in star_num]}
        common_den = pmul(circle_den,star_den)
        common = {moving:[pmul(p,star_den) for p in circle_num],
                  target:[pmul(p,circle_den) for p in star_num]}
        for vertex in panel_anchors:
            if vertex not in common:
                common[vertex] = [pscale(common_den,value) for value in fixed[vertex]]
        for vertex,coefficients in zip(panel_vertices,panel_coefficients):
            if vertex in fixed or vertex in self.coordinates: continue
            numerators=[]
            for axis in range(3):
                numerator=[arb(0)]
                for anchor,coefficient in zip(panel_anchors,coefficients):
                    numerator=padd(numerator,pscale(common[anchor][axis],coefficient))
                numerators.append(numerator)
            self.coordinates[vertex]=[RationalRange(p,common_den) for p in numerators]

    def ranges(self,t):
        # Many two-angle cells share this EXACT one-angle interval. Cache its
        # proven range, not a rounded display string or a numerical sample.
        key=(ctx.prec,t.lower().fmpq(),t.upper().fmpq())
        if key in self._cache:
            self._cache.move_to_end(key)
            return dict(self._cache[key])
        out={}
        for vertex,functions in self.coordinates.items():
            row=[function.range(t) for function in functions]
            if all(value is not None and value.is_finite() for value in row):
                out[vertex]=tuple(row)
        self._cache[key]=dict(out)
        if len(self._cache)>2048:self._cache.popitem(last=False)
        return out
