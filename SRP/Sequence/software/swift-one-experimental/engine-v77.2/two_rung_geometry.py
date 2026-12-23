"""Outward-rounded absence proof for the two-rung hinge patch.

Reflection in the plane of the fixed square gives theta/pi in [0,1].
Reflection in x=0 identifies the two construction rules, while both wings
choose their three trilateration signs independently. A rung pair survives
only if both squared distances contain one on the same angle interval.
"""
from functools import lru_cache
from time import monotonic

from flint import arb, ctx, fmpq

PRECISION = 100
MAX_DEPTH = 40

with ctx.workprec(PRECISION):
    ONE = arb(1)
    ZERO = arb(0)
    HALF = ONE / 2
    ROOT5 = arb(5).sqrt()
    PHI = (1 + ROOT5) / 2
    SIN72 = ((5 + ROOT5) / 8).sqrt()
    SIN36 = ((5 - ROOT5) / 8).sqrt()
    COS108 = 1 - (PHI + 1) / 2

    # If the unit vector to the new vertex has dot products 1/2 and q with
    # the two unit center directions, their mutual dot lies in this interval.
    K9_MAX = 1 - (PHI-1)**2 / 2
    K2_RADIUS = ((1-HALF**2)*(1-COS108**2)).sqrt()
    K2_RANGE = (HALF*COS108 - K2_RADIUS).union(HALF*COS108 + K2_RADIUS)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def scale(a, c):
    return tuple(x * c for x in a)


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def sq(x):
    lower, upper = x.abs_lower(), x.abs_upper()
    return (lower*lower).union(upper*upper)


def norm2(a):
    return sum(sq(x) for x in a)


def intersect_spheres(a, b, c, q, allowed, known_dot=None):
    u, v = sub(b, a), sub(c, a)
    k = dot(u, v) if known_dot is None else known_dot
    if not k.is_finite():
        raise ArithmeticError("Nonfinite anchor dot product")
    if not k.overlaps(allowed):
        return ()
    k = k.intersection(allowed)
    gram = 1 - sq(k)
    if not gram > 0:
        raise ArithmeticError("Anchor independence was not proved")
    disc = (1-HALF*HALF)*(1-q*q) - sq(k-HALF*q)
    if disc < 0:
        return ()
    # At a tangent root the two enclosures coincide and both remain valid.
    root = disc.sqrt() if disc > 0 else ZERO.union(disc.upper().sqrt())
    offset = scale(cross(u, v), root / gram)
    foot = add(a, add(scale(u, (HALF-k*q)/gram), scale(v, (q-k*HALF)/gram)))
    children = (add(foot, offset), sub(foot, offset))
    if not all(x.is_finite() for child in children for x in child):
        raise ArithmeticError("Nonfinite vertex enclosure")
    return children


def wing_tips(angle_over_pi):
    c, s = angle_over_pi.cos_pi(), angle_over_pi.sin_pi()
    p15, p4 = (HALF, ZERO, ZERO), (HALF, ONE, ZERO)
    p16 = (PHI/2, SIN72*c, SIN72*s)
    p19 = (ZERO, (SIN72+SIN36)*c, (SIN72+SIN36)*s)
    wings = []
    for p8 in intersect_spheres(p15, p4, p16, HALF, (-HALF).union(SIN72), SIN72*c):
        for p9 in intersect_spheres(p16, p8, p19, HALF, (-HALF).union(K9_MAX)):
            for p2 in intersect_spheres(p8, p4, p9, COS108, K2_RANGE):
                p5 = add(p9, scale(sub(p2, p8), PHI))
                p10 = add(p2, scale(sub(p9, p8), PHI))
                wings.append((p5, p10))
    return wings


def survives(angle_over_pi):
    wings = wing_tips(angle_over_pi)
    for i, left in enumerate(wings):
        for j, right in enumerate(wings):
            for a, b in zip(left, right):
                if i == j:
                    distance = 4*sq(a[0])
                else:
                    distance = norm2((a[0]+b[0], a[1]-b[1], a[2]-b[2]))
                if not distance.is_finite():
                    raise ArithmeticError("Nonfinite rung enclosure")
                if not distance.contains(1):
                    break
            else:
                return True
    return False


def angle_cell(depth, index):
    denominator = 1 << (depth + 1)
    return arb(fmpq(2 * index + 1, denominator), fmpq(1, denominator))


def excluded_cover(deadline):
    """List terminal depths in left-to-right order; indices are implicit."""
    leaves = []
    stack = [(0, 0)]
    with ctx.workprec(PRECISION):
        while stack:
            if monotonic() >= deadline:
                raise TimeoutError("Two-rung cover exhausted its allowance")
            depth, index = stack.pop()
            if not survives(angle_cell(depth, index)):
                leaves.append(depth)
            elif depth == MAX_DEPTH:
                return None
            else:
                stack.extend(((depth + 1, 2 * index + 1), (depth + 1, 2 * index)))
    return leaves


@lru_cache(maxsize=1)
def replay(depths):
    """Reconstruct every closed dyadic leaf and recheck both joining bars."""
    position, entire = 0, 1 << MAX_DEPTH
    with ctx.workprec(PRECISION):
        for depth in depths:
            if type(depth) is not int or not 0 <= depth <= MAX_DEPTH:
                return False
            width = entire >> depth
            if position % width or position + width > entire:
                return False
            if survives(angle_cell(depth, position // width)):
                return False
            position += width
    return position == entire
