"""Outward Arb intersection that never widens the retained input ball.

Arb stores a low-precision radius. Rounding the usual intersection around its
midpoint can protrude beyond a shared endpoint of the old ball. When possible,
anchor the rounded-radius ball at one endpoint of the exact dyadic intersection
instead. Exact endpoint checks authorize the result; failure retains the old
ball. This never replaces an outward enclosure by an inward approximation.
"""
from flint import arb, ctx


def endpoints(value):
    midpoint, radius = value.mid().fmpq(), value.rad().fmpq()
    return midpoint-radius, midpoint+radius


def anchored_intersection(old, restriction):
    if restriction.contains(old):
        return old
    if old.contains(restriction):
        return restriction
    candidate = old.intersection(restriction)  # raises on disjoint inputs
    if old.contains(candidate):
        return candidate if not candidate.contains(old) else old
    if not old.is_finite() or not restriction.is_finite():
        return old
    old_lo, old_hi = endpoints(old)
    new_lo, new_hi = endpoints(restriction)
    lo, hi = max(old_lo, new_lo), min(old_hi, new_hi)
    if lo > hi:
        raise ValueError('Disjoint exact dyadic endpoints')
    radius = arb(0, (hi-lo)/2).rad()
    radius_q = radius.fmpq()
    rm, re = map(int, radius.man_exp())
    # Public Arb construction rounds its radius upward once more. Supply an
    # immediately smaller dyadic, then require the stored radius to be exact.
    radius_argument = ((rm << 64)-1, re-64) if rm else (0, 0)
    for midpoint in (lo+radius_q, hi-radius_q):
        numerator, denominator = int(midpoint.p), int(midpoint.q)
        assert denominator > 0 and denominator & (denominator-1) == 0
        exponent = -(denominator.bit_length()-1)
        with ctx.workprec(max(ctx.prec, abs(numerator).bit_length()+2)):
            result = arb((numerator, exponent), radius_argument)
        if result.rad().fmpq() != radius_q:
            continue
        left, right = endpoints(result)
        if old_lo <= left <= lo <= hi <= right <= old_hi:
            return result
    return old
