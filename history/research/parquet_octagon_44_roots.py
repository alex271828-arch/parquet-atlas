"""Certified fold parameters for the three outer-link candidates of the (4,4) belt.

x is the cosine of the interior dihedral on any mixed 6--12 seed edge.
Each mixed triangle tip has the sector chain (4,3,3). The two 6--6 edge
panels are trapezoids; a 12--12 panel can be a triangle or a trapezoid.
"""

from fractions import Fraction
from typing import NamedTuple

from flint import arb, arb_series, ctx, fmpq

from parquet_hp_window import quad_domain
from parquet_layer_links import _interval_convex, cross, interval_outer_link
from parquet_mixed_chains import REAL
from parquet_octagon_55_windows import spoke_cosines


# These disjoint rational intervals are checked for existence, uniqueness
# and exhaustiveness, so no accuracy assumption on their origin is needed.
ISOLATORS = {
    label: (Fraction(start, 10**6), Fraction(start + 1, 10**6))
    for label, start in ((9, -126680), (10, -76984), (11, -8761))
}
COVER = (Fraction(-5, 32), Fraction(5, 32))


class FoldRoot(NamedTuple):
    bracket: tuple[Fraction, Fraction]
    allows_12_trapezoid: bool


def rational(value):
    return fmpq(value.numerator, value.denominator)


def root_ball(bracket):
    """Outward-rounded Arb enclosure of a pair of rational endpoints."""
    left, right = bracket
    return arb(rational(left)).union(arb(rational(right)))


def _exhaust_complement():
    """Exclude every point of the closed cover outside the three isolators."""
    low, high = quad_domain(12, (3, 3, 3))
    assert REAL.lt(REAL(rational(COVER[0])), low)
    assert REAL.lt(high, REAL(rational(COVER[1])))
    boxes = [COVER]
    while boxes:
        left, right = boxes.pop()
        if any(a <= left and right <= b for a, b in ISOLATORS.values()):
            continue
        x = root_ball((left, right))
        equal6, mixed6 = spoke_cosines(6, 4, x)
        equal12, mixed12 = spoke_cosines(12, 3, x)
        if interval_outer_link((4, 3, 3), (mixed6, mixed12)) is False:
            continue
        if interval_outer_link((4, 6), (equal6,)) is False:
            continue
        if (interval_outer_link((3, 3, 3), (equal12, equal12)) is False and
                interval_outer_link((3, 6), (equal12,)) is False):
            continue
        if right - left < Fraction(1, 2**45):
            raise ArithmeticError(f"Unresolved interval {(left, right)}")
        middle = (left + right) / 2
        boxes.extend(((left, middle), (middle, right)))


def _mixed_spoke_on_isolator(face, middle, x):
    """Strict square-root branch of spoke_cosines, also for Taylor series.

    The coarse cover uses the original interval routine, which clips the
    discriminant at zero near the domain boundary. On a root isolator
    every radicand is positive, so Arb can differentiate this expression.
    """
    face_angle = fmpq(face - 2, face)
    middle_angle = fmpq(middle - 2, middle)
    cf, sf = arb.cos_pi_fmpq(face_angle), arb.sin_pi_fmpq(face_angle)
    cm, sm = arb.cos_pi_fmpq(middle_angle), arb.sin_pi_fmpq(middle_angle)
    c, s = arb(1)/2, arb(3).sqrt()/2
    t = c*cf + x*(s*sf)
    ell = (c - t*cf)/sf
    h = (1 - x*x).sqrt()*s
    p = (cm - t*c)/s
    norm = ell*ell + h*h
    outgoing = (ell*p - h*(norm - p*p).sqrt())/norm
    return (cf*c + outgoing*(sf*s) - c*cm)/(s*sm)


def _mixed_chain(x):
    """Four unit rays at a mixed triangle tip spanning 90, 60, 60 degrees."""
    u = _mixed_spoke_on_isolator(6, 4, x)
    v = _mixed_spoke_on_isolator(12, 3, x)
    c, s = arb(1)/2, arb(3).sqrt()/2
    first, second = (arb(1), arb(0), arb(0)), (arb(0), arb(1), arb(0))
    third = (s*u, c, s*(1 - u*u).sqrt())
    normal = cross(second, third)
    sin_v = (1 - v*v).sqrt()
    fourth = tuple(c*(1-v)*a + v*b + sin_v*d for a, b, d in zip(third, second, normal))
    return first, second, third, fourth


def _gap(x):
    # The first ray is (1,0,0).
    return _mixed_chain(x)[-1][0]


def _isolate(label, bracket):
    left, right = bracket
    x = root_ball(bracket)
    for face, middle in ((6, 4), (12, 3)):
        low, high = quad_domain(face, (3, middle, 3))
        assert REAL.lt(low, REAL(rational(left))) and REAL.lt(REAL(rational(right)), high)

    rays = _mixed_chain(x)
    assert _interval_convex(rays) is True
    gap = rays[-1][0]
    # The 150-degree unused angle budget permits at most two new sectors.
    # If two occur they must both be 60 degrees, too short for this gap.
    assert -1 < gap and gap < -arb(1)/2
    index = 2*arb.pi()/(arb.pi() - gap.acos())
    assert index.unique_fmpz() == label and Fraction(label-2, label) < Fraction(5, 6)
    target = arb.cos_pi_fmpq(fmpq(label-2, label))
    assert _gap(arb(rational(left))) > target and _gap(arb(rational(right))) < target
    assert _gap(arb_series([x, 1], 2))[1] < 0

    equal6, _ = spoke_cosines(6, 4, x)
    equal12, _ = spoke_cosines(12, 3, x)
    assert interval_outer_link((4, 6), (equal6,)) is True
    assert interval_outer_link((3, 3, 3), (equal12, equal12)) is True
    trapezoid = interval_outer_link((3, 6), (equal12,))
    assert trapezoid is not None

    for _ in range(90):
        middle = (left + right)/2
        residual = _gap(arb(rational(middle))) - target
        if residual > 0:
            left = middle
        elif residual < 0:
            right = middle
        else:
            raise ArithmeticError(f"Unresolved sign for label {label} at x={middle}")
    return FoldRoot((left, right), trapezoid)


def certified_roots():
    """Map each forced mixed-tip label to its fold and 12--12 panel options."""
    with ctx.workprec(192):
        _exhaust_complement()
        return {label: _isolate(label, bracket) for label, bracket in ISOLATORS.items()}
