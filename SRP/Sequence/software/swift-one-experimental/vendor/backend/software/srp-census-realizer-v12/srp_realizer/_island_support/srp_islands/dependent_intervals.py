"""Outward Taylor enclosures for a single, shared real parameter.

``point[k]`` encloses f^(k)(m)/k! at the centre; ``jet[k]`` encloses
the same derivative on the whole interval.  Taylor's theorem may therefore
intersect the natural value enclosure with a centred remainder enclosure.
All divisions and square roots used here must be smooth on that interval.
Feasibility-only contractions must never be passed off as derivative bounds.
"""
from flint import arb


class NonsmoothInterval(ArithmeticError):
    pass


def _product(a, b):
    return [sum((a[j]*b[k-j] for j in range(k+1)), arb(0))
            for k in range(len(a))]


def _inverse(a):
    if a[0].contains(0):
        raise NonsmoothInterval('Denominator interval contains zero')
    out = [1/a[0]]
    for k in range(1, len(a)):
        out.append(-sum((a[j]*out[k-j] for j in range(1, k+1)), arb(0))/a[0])
    return out


def _sqrt(a):
    if not a[0] > 0:
        raise NonsmoothInterval('Square root is not strictly smooth on this interval')
    out = [a[0].sqrt()]
    for k in range(1, len(a)):
        out.append((a[k]-sum((out[j]*out[k-j] for j in range(1, k)), arb(0)))/(2*out[0]))
    return out


class Taylor:
    __slots__ = ('point', 'jet', 'delta', 'order')

    def __init__(self, point, jet, delta):
        self.point = tuple(point)
        self.jet = list(jet)
        self.delta = delta
        self.order = len(jet)-1
        if self.order:
            # Horner form of sum(point[k]*h**k,k<n)+jet[n]*h**n.
            bound = jet[-1]
            for value in reversed(point[:-1]):
                bound = value + delta*bound
            self.jet[0] = self.jet[0].intersection(bound)
        if not self.jet[0].is_finite():
            raise NonsmoothInterval('Nonfinite Taylor enclosure')

    @classmethod
    def variable(cls, interval, order=2):
        if order < 1:
            raise ValueError('Taylor order must be positive')
        point = [interval.mid(), arb(1)] + [arb(0)]*(order-1)
        jet = [interval, arb(1)] + [arb(0)]*(order-1)
        return cls(point, jet, arb(0, interval.rad()))

    @property
    def value(self):
        return self.jet[0]

    def constant(self, value):
        value = value if isinstance(value, arb) else arb(value)
        terms = [value]+[arb(0)]*self.order
        return Taylor(terms, terms, self.delta)

    def _other(self, value):
        if isinstance(value, Taylor):
            if value.order != self.order or value.delta is not self.delta:
                raise ValueError('Cannot combine different Taylor parameter domains')
            return value
        return self.constant(value)

    def __add__(self, other):
        other = self._other(other)
        return Taylor([a+b for a,b in zip(self.point,other.point)],
                      [a+b for a,b in zip(self.jet,other.jet)], self.delta)
    __radd__ = __add__

    def __neg__(self):
        return Taylor([-x for x in self.point], [-x for x in self.jet], self.delta)

    def __sub__(self, other): return self + -self._other(other)
    def __rsub__(self, other): return self._other(other) + -self

    def __mul__(self, other):
        other = self._other(other)
        return Taylor(_product(self.point,other.point), _product(self.jet,other.jet), self.delta)
    __rmul__ = __mul__

    def reciprocal(self):
        return Taylor(_inverse(self.point), _inverse(self.jet), self.delta)

    def __truediv__(self, other): return self*self._other(other).reciprocal()
    def __rtruediv__(self, other): return self._other(other)*self.reciprocal()

    def __pow__(self, exponent):
        if not isinstance(exponent,int):
            raise TypeError('Taylor integer powers only; use sqrt explicitly')
        if exponent < 0: return (self**(-exponent)).reciprocal()
        out = self.constant(1)
        base = self
        while exponent:
            if exponent & 1: out = out*base
            exponent >>= 1
            if exponent: base = base*base
        return out

    def sqrt(self):
        return Taylor(_sqrt(self.point), _sqrt(self.jet), self.delta)


def value(x):
    return x.value if isinstance(x,Taylor) else x


def dyadic_cell(index, depth):
    """Closed partition cell of [-1,1]; exact integer endpoint arithmetic."""
    if not (isinstance(index,int) and isinstance(depth,int) and depth >= 0 and 0 <= index < 2**depth):
        raise ValueError('Invalid dyadic cell')
    radius = arb(2)**(-depth)
    midpoint = -1+(2*index+1)*radius
    return midpoint+arb(0,radius)


def dyadic_endpoints(index, depth):
    """Exact endpoints; Arb's enclosing ball radius can be slightly wider."""
    if not (isinstance(index,int) and isinstance(depth,int) and depth >= 0 and 0 <= index < 2**depth):
        raise ValueError('Invalid dyadic cell')
    step = arb(2)**(1-depth)
    return -1+index*step, -1+(index+1)*step
