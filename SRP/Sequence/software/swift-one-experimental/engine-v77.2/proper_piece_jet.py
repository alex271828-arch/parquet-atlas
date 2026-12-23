"""Outward first derivatives and a branch-local two-variable Krawczyk step.

Every Jet represents ONE smooth expression on the whole input rectangle.  Its
derivatives must never be obtained by differentiating feasibility-only clipping.
DomainUnknown retains the branch; DomainEmpty is reserved for a strictly
negative square-root radicand.  No numerical tolerance proves an exclusion.

This experiment is independent of the frozen v64 engine.  python-flint/Arb
provides outward ball arithmetic at the caller's selected precision.
"""
from dataclasses import dataclass
from fractions import Fraction
from flint import arb
from monotone_ball import anchored_intersection


class DomainUnknown(ValueError):
    """The chosen expression is not proved smooth throughout the rectangle."""


class DomainEmpty(ValueError):
    """A required real square root has a strictly negative enclosure."""


def exact(value):
    """Enclose an exact scalar.  Binary floats, if used, are exact dyadics."""
    if isinstance(value, arb):
        result = value
    elif isinstance(value, Fraction):
        result = arb(value.numerator) / value.denominator
    else:
        result = arb(value)
    if not result.is_finite():
        raise DomainUnknown("nonfinite interval")
    return result


def fraction(value):
    """Convert an exact finite Arb endpoint to its exact rational value."""
    value = exact(value)
    q = value.fmpq()
    return Fraction(int(q.p), int(q.q))


def interval(lo, hi):
    """Enclose a rational interval without changing its authoritative bounds."""
    lo, hi = Fraction(lo), Fraction(hi)
    if lo > hi:
        raise ValueError("reversed interval")
    return exact(lo).union(exact(hi))


def square(value):
    value = exact(value)
    return (value.abs_lower() ** 2).union(value.abs_upper() ** 2)


def _intersect_preserving(old, other):
    if not old.overlaps(other):
        raise ArithmeticError("same-function bounds are disjoint")
    return anchored_intersection(old, other)


class CenterContext:
    """One explicit namespace for a rectangle and its exact midpoint.

    This is an evaluation context, never global mutable state.  Centered Jets
    from different contexts cannot be combined.  Stored c values enclose the
    same expression at this one midpoint; they are not feasible-locus clips.
    """
    def __init__(self, box, *, hessian=False):
        self.box = tuple((Fraction(lo), Fraction(hi)) for lo, hi in box)
        if len(self.box) != 2 or any(lo > hi for lo, hi in self.box):
            raise ValueError("expected two ordered rational intervals")
        self.mid = tuple((lo + hi) / 2 for lo, hi in self.box)
        self.radii = tuple((hi - lo) / 2 for lo, hi in self.box)
        self.offsets = tuple(interval(-r, r) for r in self.radii)
        self.hessian = bool(hessian)

    def variable(self, axis):
        if type(axis) is not int or axis not in (0, 1):
            raise ValueError("variable axis must be zero or one")
        return Jet(interval(*self.box[axis]),
                   tuple(arb(int(i == axis)) for i in (0, 1)),
                   c=exact(self.mid[axis]), space=self,
                   h=(arb(0),arb(0),arb(0)) if self.hessian else None,
                   cd=tuple(arb(int(i == axis)) for i in (0,1)) if self.hessian else None)


@dataclass(frozen=True, eq=False)
class Jet:
    v: arb
    d: tuple
    c: object = None
    space: object = None
    h: object = None  # interval (d00,d01,d11), optional
    cd: object = None  # midpoint gradient, optional

    def __post_init__(self):
        if len(self.d) != 2:
            raise ValueError("two derivative coordinates required")
        value = exact(self.v)
        derivative = tuple(exact(x) for x in self.d)
        center = self.c
        hessian = None if self.h is None else tuple(exact(x) for x in self.h)
        center_gradient = None if self.cd is None else tuple(exact(x) for x in self.cd)
        if hessian is not None and len(hessian) != 3:
            raise ValueError("two-variable symmetric Hessian requires three entries")
        if center_gradient is not None and len(center_gradient) != 2:
            raise ValueError("midpoint gradient requires two entries")
        if self.space is not None and self.space.hessian:
            if hessian is None:
                raise ValueError("Hessian context requires interval second derivatives")
            if center_gradient is not None:
                center_gradient = tuple(_intersect_preserving(x,y)
                                        for x,y in zip(center_gradient,derivative))
                rows = ((hessian[0],hessian[1]),(hessian[1],hessian[2]))
                derivative = tuple(_intersect_preserving(old,mid+sum(x*delta for x,delta
                                       in zip(row,self.space.offsets)))
                                   for old,mid,row in zip(derivative,center_gradient,rows))
        if center is not None:
            if self.space is None:
                raise ValueError("a center enclosure requires its shared rectangle")
            center = _intersect_preserving(exact(center), value)
            bound = center + sum(x * delta for x, delta
                                 in zip(derivative, self.space.offsets))
            if bound.is_finite():
                value = _intersect_preserving(value, bound)
        object.__setattr__(self, "v", value)
        object.__setattr__(self, "d", derivative)
        object.__setattr__(self, "c", center)
        object.__setattr__(self, "h", hessian)
        object.__setattr__(self, "cd", center_gradient)

    @staticmethod
    def context(box, *, hessian=False):
        return CenterContext(box, hessian=hessian)

    @staticmethod
    def _space(a, b):
        if a.space is not None and b.space is not None and a.space is not b.space:
            raise ValueError("cannot combine different centered rectangles")
        context = a.space if a.space is not None else b.space
        if context is not None:
            for value in (a, b):
                # Arb's != is definite inequality: an interval containing
                # zero can satisfy neither ==0 nor !=0.  Only an exact zero
                # derivative permits treating an unbound Jet as a constant.
                if value.space is None and any(not d.is_zero() for d in value.d):
                    raise ValueError("cannot mix unbound and centered variables")
        return context

    @staticmethod
    def _center(value, context):
        if context is None:
            return None
        return value.c if value.space is not None else value.v

    @staticmethod
    def _center_op(a, b, context, operation):
        ca, cb = Jet._center(a, context), Jet._center(b, context)
        if ca is None or cb is None:
            return None
        result = operation(ca, cb)
        return result if result.is_finite() else None

    @staticmethod
    def _hessian(value, context):
        if context is None or not context.hessian:
            return None
        return value.h if value.space is not None else (arb(0),arb(0),arb(0))

    @staticmethod
    def _center_gradient(value, context):
        if context is None or not context.hessian:
            return None
        return value.cd if value.space is not None else (arb(0),arb(0))

    @staticmethod
    def _gradient_op(a, b, context, operation):
        if context is None or not context.hessian:
            return None
        ca,cb = Jet._center(a,context),Jet._center(b,context)
        da,db = Jet._center_gradient(a,context),Jet._center_gradient(b,context)
        if ca is None or cb is None or da is None or db is None:
            return None
        result = tuple(operation(ca,cb,da,db))
        return result if all(x.is_finite() for x in result) else None

    @classmethod
    def constant(cls, value):
        if isinstance(value, cls):
            return value
        return cls(exact(value), (arb(0), arb(0)))

    @classmethod
    def variable(cls, value, axis):
        if type(axis) is not int or axis not in (0, 1):
            raise ValueError("variable axis must be zero or one")
        return cls(exact(value), tuple(arb(int(i == axis)) for i in (0, 1)))

    def __add__(a, b):
        b = Jet.constant(b)
        space = Jet._space(a, b)
        ah,bh = Jet._hessian(a,space),Jet._hessian(b,space)
        return Jet(a.v + b.v, tuple(x + y for x, y in zip(a.d, b.d)),
                   c=Jet._center_op(a, b, space, lambda x,y:x+y), space=space,
                   h=None if ah is None else tuple(x+y for x,y in zip(ah,bh)),
                   cd=Jet._gradient_op(a,b,space,lambda ca,cb,da,db:(x+y for x,y in zip(da,db))))

    __radd__ = __add__

    def __neg__(a):
        return Jet(-a.v, tuple(-x for x in a.d),
                   c=None if a.c is None else -a.c, space=a.space,
                   h=None if a.h is None else tuple(-x for x in a.h),
                   cd=None if a.cd is None else tuple(-x for x in a.cd))

    def __sub__(a, b):
        return a + -Jet.constant(b)

    def __rsub__(a, b):
        return Jet.constant(b) + -a

    def __mul__(a, b):
        if b is a:
            return a ** 2
        b = Jet.constant(b)
        space = Jet._space(a, b)
        ah,bh = Jet._hessian(a,space),Jet._hessian(b,space)
        hessian = None
        if ah is not None:
            hessian = tuple(ah[k]*b.v+a.d[i]*b.d[j]+a.d[j]*b.d[i]+a.v*bh[k]
                            for k,(i,j) in enumerate(((0,0),(0,1),(1,1))))
        return Jet(a.v * b.v,
                   tuple(x * b.v + a.v * y for x, y in zip(a.d, b.d)),
                   c=Jet._center_op(a, b, space, lambda x,y:x*y), space=space,
                   h=hessian,cd=Jet._gradient_op(a,b,space,
                           lambda ca,cb,da,db:(x*cb+ca*y for x,y in zip(da,db))))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = Jet.constant(b)
        if not abs(b.v) > 0:
            raise DomainUnknown("denominator includes zero")
        value = exact(a.v / b.v)
        space = Jet._space(a, b)
        derivative = tuple((x-value*y)/b.v for x,y in zip(a.d,b.d))
        center = Jet._center_op(a,b,space,lambda x,y:x/y)
        ah,bh = Jet._hessian(a,space),Jet._hessian(b,space)
        hessian = None
        if ah is not None:
            hessian = tuple((ah[k]-value*bh[k]-derivative[i]*b.d[j]-derivative[j]*b.d[i])/b.v
                            for k,(i,j) in enumerate(((0,0),(0,1),(1,1))))
        return Jet(value,derivative,c=center,space=space,h=hessian,
                   cd=None if center is None else Jet._gradient_op(a,b,space,
                           lambda ca,cb,da,db:((x-center*y)/cb for x,y in zip(da,db))))

    def __rtruediv__(a, b):
        return Jet.constant(b) / a

    def __pow__(a, exponent):
        if type(exponent) is not int:
            raise TypeError("Jet supports integer powers only")
        if exponent == 0:
            return Jet.constant(1)
        if exponent == 1:
            return a
        if exponent == 2:
            hessian = None
            if a.h is not None:
                hessian = (2*(square(a.d[0])+a.v*a.h[0]),
                           2*(a.d[0]*a.d[1]+a.v*a.h[1]),
                           2*(square(a.d[1])+a.v*a.h[2]))
            return Jet(square(a.v), tuple(2 * a.v * x for x in a.d),
                       c=None if a.c is None else square(a.c),space=a.space,h=hessian,
                       cd=None if a.c is None or a.cd is None else tuple(2*a.c*x for x in a.cd))
        if exponent < 0:
            return 1 / (a ** -exponent)
        half = a ** (exponent // 2)
        result = half ** 2
        return result * a if exponent % 2 else result

    def sqrt(a):
        if a.v < 0:
            raise DomainEmpty("strictly negative square-root radicand")
        if not a.v > 0:
            # A constant zero function is smooth, but a zero interval with
            # zero first derivative does not prove constancy.  Conservatively
            # retain it as a singular branch instead of making that inference.
            raise DomainUnknown("square-root radicand not strictly positive")
        value = exact(a.v.sqrt())
        denominator = exact(2 * value)
        if not denominator > 0:
            raise DomainUnknown("square-root derivative denominator uncertain")
        center = a.c.sqrt() if a.c is not None and a.c >= 0 else None
        derivative = tuple(x/denominator for x in a.d)
        hessian = None
        if a.h is not None:
            hessian = ((a.h[0]-2*square(derivative[0]))/denominator,
                       (a.h[1]-2*derivative[0]*derivative[1])/denominator,
                       (a.h[2]-2*square(derivative[1]))/denominator)
        return Jet(value,derivative,c=center,space=a.space,h=hessian,
                   cd=None if center is None or a.cd is None or not center>0
                      else tuple(x/(2*center) for x in a.cd))


def centered_value(value, center_value, box):
    """Same-function mean-value bound; no derivative of a clipped value.

    The caller supplies a Jet over box and an independently evaluated value at
    its exact rational midpoint.  Both must be the same smooth expression.
    This helper returns a value interval only and does not alter the Jet.
    """
    radius = tuple((Fraction(hi) - Fraction(lo)) / 2 for lo, hi in box)
    bound = exact(center_value)
    for derivative, rad in zip(value.d, radius):
        bound += derivative * interval(-rad, rad)
    if not bound.overlaps(value.v):
        raise ArithmeticError("same-function mean-value bounds are disjoint")
    return value.v.intersection(bound)


@dataclass(frozen=True)
class KrawczykResult:
    box: object  # tuple of rational endpoint pairs, or None if excluded
    image: tuple
    error_matrix: tuple
    norm_upper: object
    excluded: bool
    contracted: bool
    unique_selected_system: bool


def krawczyk(box, center_values, jacobian, preconditioner):
    """Sound contraction for one fixed smooth two-equation branch.

    box has exact rational endpoints. center_values encloses F(mid(box));
    jacobian encloses DF everywhere on box. preconditioner is one fixed exact
    rational 2x2 matrix, NOT an interval inverse varying across the rectangle.
    Any such matrix permits contraction/exclusion; a verified nonsingular one
    and a contraction norm are also required for the uniqueness indication.

    A unique root of these two selected equations says nothing by itself about
    other closure equations or geometric admissibility.
    """
    box = tuple((Fraction(lo), Fraction(hi)) for lo, hi in box)
    if len(box) != 2 or any(lo > hi for lo, hi in box):
        raise ValueError("expected two ordered rational intervals")
    if len(center_values) != 2 or len(jacobian) != 2:
        raise ValueError("expected two equations")
    if any(len(row) != 2 for row in jacobian) or len(preconditioner) != 2:
        raise ValueError("expected 2x2 matrices")
    if any(len(row) != 2 for row in preconditioner):
        raise ValueError("expected 2x2 preconditioner")
    rational_c = tuple(tuple(Fraction(x) for x in row) for row in preconditioner)
    c = tuple(tuple(exact(x) for x in row) for row in rational_c)
    f = tuple(exact(x) for x in center_values)
    j = tuple(tuple(exact(x) for x in row) for row in jacobian)
    mid = tuple((lo + hi) / 2 for lo, hi in box)
    rad = tuple((hi - lo) / 2 for lo, hi in box)
    offsets = tuple(interval(-r, r) for r in rad)
    error = tuple(tuple(arb(int(i == k)) - sum(c[i][l] * j[l][k]
                                                   for l in (0, 1))
                        for k in (0, 1)) for i in (0, 1))
    image = tuple(exact(mid[i]) - sum(c[i][l] * f[l] for l in (0, 1))
                  + sum(error[i][k] * offsets[k] for k in (0, 1))
                  for i in (0, 1))
    image = tuple(exact(x) for x in image)
    intersection = tuple((max(lo, fraction(y.lower())),
                          min(hi, fraction(y.upper())))
                         for (lo, hi), y in zip(box, image))
    excluded = any(lo > hi for lo, hi in intersection)
    det = rational_c[0][0] * rational_c[1][1] - rational_c[0][1] * rational_c[1][0]
    norm_upper = None
    unique = False
    if all(r > 0 for r in rad):
        row_norms = [sum(error[i][k].abs_upper() * exact(rad[k])
                         for k in (0, 1)) / exact(rad[i]) for i in (0, 1)]
        norm_upper = max(fraction(n.upper()) for n in row_norms)
        strict_inside = all(fraction(y.lower()) > lo and fraction(y.upper()) < hi
                            for (lo, hi), y in zip(box, image))
        unique = bool(det and norm_upper < 1 and strict_inside and not excluded)
    return KrawczykResult(None if excluded else intersection, image, error,
                          norm_upper, excluded,
                          bool(not excluded and intersection != box), unique)
