"""Independent first-order Arb enclosures in finitely many shared parameters.

No geometric interpreter or exclusion rule. An Affine value encloses its real-
defined expression on a fixed epsilon box [-1,1]^d. Domain fallbacks are explicit;
using this number never proves that an original division/root is admissible.
"""
from dataclasses import dataclass
from flint import arb


class NoRealValues(ValueError):
    """A square-root argument has a rigorously strictly negative upper bound."""


def _ball(x):
    value=arb(x)
    if value.is_nan():raise ValueError('NaN is not an input enclosure')
    return value


def _whole():
    return arb(0,'inf')


def _safe(value):
    # An indeterminate extended-interval operation is unknown, never empty.
    return _whole() if value.is_nan() else value


def _square(value):
    if not value.is_finite():return _whole()
    return (value.abs_lower()**2).union(value.abs_upper()**2)


class Space:
    """One shared epsilon namespace; different boxes must never be mixed."""
    def __init__(self,dimension):
        if type(dimension)is not int or dimension<1:
            raise ValueError('Expected a positive finite parameter dimension')
        # Keep the v56 arithmetic. One additional axis is reserved only for
        # the single independent height partition allowed on a finite branch.
        self.parameter_dimension=dimension
        self.dimension=dimension+1
        self.height_axis=dimension
        self.shared_root_count=0

    def constant(self,value):
        value=_ball(value)
        return Affine(self,value,(arb(0),)*self.dimension,arb(0),value)

    def parameter(self,domain,axis=0):
        domain=_ball(domain)
        if not domain.is_finite():raise ValueError('Parameter domain must be bounded')
        if type(axis)is not int or not 0<=axis<self.dimension:raise ValueError('Invalid axis')
        coefficients=[arb(0)]*self.dimension;coefficients[axis]=domain.rad()
        return Affine(self,domain.mid(),tuple(coefficients),arb(0),domain)


    def shared_root(self,domain,markers=()):
        """One height axis, reused only across mutually exclusive children.

        This is deliberately NOT the v59 arbitrary-root sharing rule. The sole
        caller is precompile_height_slices.slices, and checked options limit
        every finite construction branch to one such height partition. Ordinary
        v56 sqrt fallbacks remain uncorrelated interval enclosures. Separate
        height slices/signs are alternatives and are never combined.
        """
        if tuple(markers)!=('independent_small_height_slice',):
            raise ValueError('Reserved auxiliary axis is only for one height partition')
        domain=_ball(domain)
        if not domain.is_finite():raise ValueError('Finite height interval required')
        value=self.parameter(domain,axis=self.height_axis)
        if not domain.rad()==0:self.shared_root_count+=1
        return Affine(self,value.c,value.coefficients,value.remainder,value.range,tuple(markers))


@dataclass(frozen=True,eq=False)
class Affine:
    space: Space
    c: arb
    coefficients: tuple
    remainder: arb
    range: arb
    fallbacks: tuple=()

    def __post_init__(self):
        if len(self.coefficients)!=self.space.dimension:raise ValueError('Coefficient dimension changed')
        if any(not isinstance(x,arb)or x.is_nan()for x in (self.c,*self.coefficients,self.remainder,self.range)):
            raise ValueError('Expected non-NaN Arb enclosures')
        outer=self.c+self.remainder
        for coefficient in self.coefficients:
            outer=_safe(outer+arb(0,coefficient.abs_upper()))
        # Both intervals enclose the same real-defined expression. An empty
        # intersection is an invariant error, not a geometric exclusion.
        bound=_safe(outer).intersection(self.range)
        object.__setattr__(self,'range',bound)

    def __str__(self):return str(self.range)
    def __repr__(self):return 'Affine('+str(self.range)+')'
    def contains(self,value):
        return self.range.contains(self._other(value).range if isinstance(value,Affine)else value)
    def is_finite(self):return self.range.is_finite()
    def lower(self):return self.range.lower()
    def upper(self):return self.range.upper()
    def __lt__(self,other):return self.range<self._other(other).range
    def __gt__(self,other):return self.range>self._other(other).range

    @classmethod
    def constant(cls,value,*,space):
        return space.constant(value)

    @classmethod
    def variable(cls,domain,axis=0,*,space):
        return space.parameter(domain,axis)

    def restrict_range(self,bound):
        """Intersect on a caller-proved necessary locus; never erase correlation.

        The resulting invariant is conditional on the extra restriction. None
        means that locus is empty. This method supplies no geometric premise.
        """
        bound=_ball(bound)
        try:narrow=self.range.intersection(bound)
        except ValueError:return None
        return Affine(self.space,self.c,self.coefficients,self.remainder,narrow,
                      tuple(dict.fromkeys(self.fallbacks+('restricted_domain',))))

    def _finite(self):
        return all(x.is_finite()for x in (self.c,*self.coefficients,self.remainder,self.range))

    def _other(self,value):
        if not isinstance(value,Affine):return self.space.constant(value)
        if value.space is not self.space:raise ValueError('Cannot mix independent epsilon namespaces')
        return value

    def _interval(self,value,reason=None):
        markers=tuple(dict.fromkeys(self.fallbacks+((reason,)if reason else ())))
        value=_safe(value)
        return Affine(self.space,value,(arb(0),)*self.space.dimension,arb(0),value,markers)

    def at(self,*epsilon):
        """Conditional bound at fixed epsilon values; useful for tiny checks."""
        if len(epsilon)!=self.space.dimension:raise ValueError('Wrong epsilon dimension')
        result=self.c+self.remainder
        for coefficient,value in zip(self.coefficients,epsilon):
            value=_ball(value)
            if value.lower() < -1 or value.upper() > 1:raise ValueError('Epsilon outside box')
            result=_safe(result+coefficient*value)
        return _safe(result).intersection(self.range)

    def __neg__(self):
        return Affine(self.space,-self.c,tuple(-x for x in self.coefficients),-self.remainder,-self.range,self.fallbacks)

    def __add__(self,other):
        other=self._other(other);markers=tuple(dict.fromkeys(self.fallbacks+other.fallbacks))
        if not self._finite()or not other._finite():
            value=_safe(self.range+other.range)
            return Affine(self.space,value,(arb(0),)*self.space.dimension,arb(0),value,markers)
        return Affine(self.space,self.c+other.c,
            tuple(x+y for x,y in zip(self.coefficients,other.coefficients)),
            self.remainder+other.remainder,self.range+other.range,markers)

    __radd__=__add__
    def __sub__(self,other):
        other=self._other(other);markers=tuple(dict.fromkeys(self.fallbacks+other.fallbacks))
        if not self._finite()or not other._finite():
            value=_safe(self.range-other.range)
            return Affine(self.space,value,(arb(0),)*self.space.dimension,arb(0),value,markers)
        return Affine(self.space,self.c-other.c,
            tuple(x-y for x,y in zip(self.coefficients,other.coefficients)),
            self.remainder-other.remainder,self.range-other.range,markers)

    def __rsub__(self,other):return self._other(other).__sub__(self)

    def __mul__(self,other):
        other=self._other(other);markers=tuple(dict.fromkeys(self.fallbacks+other.fallbacks))
        ordinary=_safe(self.range*other.range)
        if not self._finite()or not other._finite():
            return Affine(self.space,ordinary,(arb(0),)*self.space.dimension,arb(0),ordinary,markers)
        remainder=self.c*other.remainder+other.c*self.remainder+(self.range-self.c)*(other.range-other.c)
        return Affine(self.space,self.c*other.c,
            tuple(x*other.c+self.c*y for x,y in zip(self.coefficients,other.coefficients)),
            remainder,ordinary,markers)

    __rmul__=__mul__

    def square(self):
        result=self*self
        return Affine(self.space,result.c,result.coefficients,result.remainder,
                      result.range.intersection(_square(self.range)),result.fallbacks)

    def inverse(self):
        if self.range.contains(0):return self._interval(_whole(),'inverse_zero_in_range')
        ordinary=_safe(1/self.range)
        if not self._finite()or self.c.contains(0):
            return self._interval(ordinary,'inverse_interval_only')
        denominator=_square(self.c)
        if not denominator>0:
            return self._interval(ordinary,'inverse_interval_only')
        remainder=(-self.remainder+_square(self.range-self.c)/self.range)/denominator
        return Affine(self.space,1/self.c,tuple(-x/denominator for x in self.coefficients),
                      remainder,ordinary,self.fallbacks)

    def __truediv__(self,other):return self*self._other(other).inverse()
    def __rtruediv__(self,other):return self._other(other)*self.inverse()

    def sqrt(self):
        if self.range.upper()<0:raise NoRealValues('Strictly negative square-root argument')
        if not self.range.is_finite():return self._interval(_whole(),'sqrt_unbounded_domain')
        if not self.range>0:
            # Only the real-defined part X>=0 is represented. Retain tangency
            # and uncertainty at zero without a Taylor division by sqrt(c).
            ordinary=arb(0).union(self.range.upper().sqrt())
            return self._interval(ordinary,'sqrt_nonnegative_domain')
        ordinary=self.range.sqrt()
        if not self._finite()or not self.c>0:return self._interval(ordinary,'sqrt_interval_only')
        center=self.c.sqrt();denominator=2*center
        sum_squared=_square(ordinary+center)
        # Outward ball rounding can make the square envelope contain zero
        # even when its exact inputs are positive. Never divide by that
        # uncertain enclosure; the ordinary root remains a complete bound.
        if not denominator>0 or not sum_squared>0:
            return self._interval(ordinary,'sqrt_interval_only')
        remainder=(self.remainder-_square(self.range-self.c)/sum_squared)/denominator
        return Affine(self.space,center,tuple(x/denominator for x in self.coefficients),
                      remainder,ordinary,self.fallbacks)

    sqrt_nonnegative=sqrt


def circle(t,chart=0):
    """Stereographic cosine/sine from the SAME parameter, both closed charts."""
    if type(chart)is not int or chart not in (0,1):raise ValueError('Invalid circle chart')
    square=t.square();denominator=1+square
    cosine=(1-square)/denominator;sine=2*t/denominator
    return (-cosine if chart else cosine),sine
