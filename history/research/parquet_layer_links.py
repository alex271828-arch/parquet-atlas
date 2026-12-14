"""Exact local spherical-link completion for one-layer patches with fixed spokes.

outer_link(labels, folds) checks a chain of sectors joined at known dihedrals.
outer_ring_ok(panels, corners, spokes) checks all outer vertices on the spokes;
a triangular edge-neighbour identifies consecutive spoke endpoints. Corner-only
words start at the seed and their [1] endpoint is on the incoming spoke.
"""
from fractions import Fraction
from functools import cache
from itertools import product

from flint import arb, ctx

from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, trig


@cache
def angle(n):
    return Fraction(n - 2, n)


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2],
            a[0]*b[1] - a[1]*b[0])


def convex(rays):
    # All other unit rays must lie strictly on one side of every edge plane.
    n = len(rays)
    if n < 3:
        return False
    for i in range(n):
        normal = cross(rays[i], rays[(i+1) % n])
        if any(not REAL.gt(dot(normal, rays[(i+k) % n]), 0) for k in range(2, n)):
            return False
    return True


_fold_objects = {}
_fold_values = []
_fold_buckets = {}


def fold_id(x):
    """Intern exact dihedrals. FLINT's exact real type is unhashable."""
    old = _fold_objects.get(id(x))
    if old is not None:
        return old[1]
    bucket = _fold_buckets.setdefault(repr(x), [])
    for i in bucket:
        if x == _fold_values[i]:
            break
    else:
        i = len(_fold_values)
        _fold_values.append(x)
        bucket.append(i)
    _fold_objects[id(x)] = (x, i)
    return i


def fold_cosine(i):
    """Exact cosine represented by a fold identifier."""
    return _fold_values[i]


@cache
def sin_fold(i):
    x = _fold_values[i]
    return (1-x*x).sqrt()


def known_rays(labels, ids):
    zero = REAL(0)
    c, s = trig(labels[0], True)
    rays = [(REAL(1), zero, zero), (c, s, zero)]
    for j, i in enumerate(ids, 1):
        previous, u = rays[-2:]
        v = tuple((z-c*y)/s for z, y in zip(previous, u))
        normal = tuple(y/s for y in cross(previous, u))
        c, s = trig(labels[j], True)
        x, y = _fold_values[i], sin_fold(i)
        rays.append(tuple(c*p+s*(x*q+y*r) for p, q, r in zip(u, v, normal)))
    return rays


def gap_label(cosine, budget):
    """Return the exact face label spanning a given gap, including labels >60."""
    # The cosine is strictly inside (-1,1), so some precision separates the
    # inverse image from the singularities and leaves at most one integer.
    precision = 96
    while True:
        with ctx.workprec(precision):
            pi = arb.pi()
            index = 2*pi/(pi-ball(cosine).acos())
            if index.is_finite():
                if not index.contains_integer():
                    return None
                candidate = index.unique_fmpz()
                if candidate is not None:
                    n = int(candidate)
                    if n >= 3 and angle(n) < budget and trig(n, True)[0] == cosine:
                        return n
                    return None
        precision *= 2


def extra_rays(rays, g, first, last):
    # The missing sectors are end -> w -> start. Intersect both small
    # circles with the unit sphere. Only the point on the exterior side
    # of the diagonal can belong to the convex completion.
    u, v = rays[0], rays[-1]
    p = trig(last, True)[0]
    q = trig(first, True)[0]
    denom = 1-g*g
    coeff_u, coeff_v = (p-g*q)/denom, (q-g*p)/denom
    mid = tuple(coeff_u*ui+coeff_v*vi for ui, vi in zip(u,v))
    height_sq = (1-dot(mid, mid))/denom
    if REAL.gt(height_sq, 0):
        height = height_sq.sqrt()
        return tuple(m + height*n for m,n in zip(mid, cross(u,v)))
    return None


def outer_link(labels, folds):
    """Can these fixed incident sectors occur consecutively in a convex link?"""
    labels = tuple(labels)
    if len(folds) != len(labels)-1 or not labels:
        raise ValueError("expected one known dihedral between consecutive sectors")
    ids = tuple(fold_id(x) for x in folds)
    key = min((labels, ids), (labels[::-1], ids[::-1]))
    return _outer_link(*key)


@cache
def _outer_link(labels, ids):
    used = sum(map(angle, labels))
    if used >= 2:
        return False
    if len(labels) == 1:
        return True
    if used < 1:
        # Necessarily two arcs. Rotate the middle ray u about the bisector
        # of the ends v,w through a half turn. Its image is h(v+w)-u,
        # where h=(cos(a)+cos(b))/(1+v.w)>0 since a+b<pi. Positivity of
        # h makes all four cyclic determinants strictly positive. This
        # produces a four-link with total perimeter 2(a+b)<2pi.
        return True
    with ctx.workprec(128):
        quick = interval_outer_link(labels, tuple(ball(_fold_values[i]) for i in ids))
    if quick is not None:
        return quick
    rays = known_rays(labels, ids)
    g = dot(rays[0], rays[-1])
    if g == 1:
        return convex(rays[:-1])
    if g == -1 or not convex(rays):
        # In any strictly convex completion the chord of the two ends
        # already bounds a strictly convex spherical polygon with the chain.
        return False
    budget = 2-used
    if gap_label(g, budget) is not None:
        return True
    # The budget is <=pi. Two missing sectors are then both strictly
    # smaller than 120 degrees. Three would consume the entire budget.
    for first, last in product((3,4,5), repeat=2):
        if angle(first)+angle(last) >= budget:
            continue
        w = extra_rays(rays, g, first, last)
        if w is not None and convex([*rays, w]):
            return True
    return False


def _outer_slots(panels, corners, spokes):
    if not (len(panels) == len(corners) == len(spokes)):
        raise ValueError("one edge word, corner slot and pair of folds per vertex required")
    # Each entry is (angle at incoming end, angle at outgoing end,
    # shares one outer vertex, fold on incoming spoke).
    slots = []
    for edge, corner, (left, right) in zip(panels, corners, spokes):
        if corner:
            slots.append((corner[1], corner[-1], False, left))
        slots.append((edge[-1], edge[2], len(edge) == 3, right))
    return slots


def outer_chains(panels, corners, spokes):
    """Yield each forced chain at an open outer vertex, in link order."""
    slots = _outer_slots(panels, corners, spokes)
    separators = [i for i, slot in enumerate(slots) if not slot[2]]
    if not separators:
        raise ValueError("all triangles meet at a single closed apex")
    for i in separators:
        labels = [slots[i][1]]
        folds = []
        j = (i+1) % len(slots)
        while True:
            a, _, collapsed, x = slots[j]
            labels.append(a)
            folds.append(x)
            if not collapsed:
                break
            j = (j+1) % len(slots)
        yield tuple(labels), tuple(folds)


def interval_ring_ok(panels, corners, spokes):
    """Return True or False when all required signs are certified, else None."""
    if all(len(w) == 3 for w in panels) and not any(corners):
        return False if len(panels) >= 6 else None
    unknown = False
    for labels, folds in outer_chains(panels, corners, spokes):
        value = interval_outer_link(labels, folds)
        if value is False:
            return False
        unknown |= value is None
    return None if unknown else True


def outer_ring_ok(panels, corners, spokes):
    """Check all forced outer-vertex links for a cyclic choice of full words."""
    if all(len(w) == 3 for w in panels) and not any(corners):
        slots = _outer_slots(panels, corners, spokes)
        # Every edge face is triangular and all outer endpoints coincide.
        # The spokes form a closed known link; check the last fold too.
        labels = tuple(s[0] for s in slots)
        if sum(map(angle, labels)) >= 2:
            return False
        ids = tuple(fold_id(s[3]) for s in slots[1:])
        rays = known_rays(labels, ids)
        if dot(rays[0], rays[-1]) != 1 or not convex(rays[:-1]):
            return False
        a, b = labels[-1], labels[0]
        c, s = trig(a, True)
        d, t = trig(b, True)
        return (dot(rays[-2], rays[1])-c*d)/(s*t) == slots[0][3]
    return all(outer_link(s, f) for s,f in outer_chains(panels, corners, spokes))


def _interval_convex(rays):
    n = len(rays)
    strict = True
    for i in range(n):
        normal = cross(rays[i], rays[(i+1) % n])
        for k in range(2,n):
            determinant = dot(normal, rays[(i+k) % n])
            if determinant < 0:
                return False
            if not determinant > 0:
                strict = False
    return True if strict else None


def possible_outer_link(labels, arb_folds):
    """Fast one-sided test. False certifies exclusion, True requires exact checking."""
    return interval_outer_link(labels, arb_folds) is not False


def interval_outer_link(labels, arb_folds):
    """Outward intervals decide strict tests; None requests exact arithmetic."""
    from parquet_hp_outer import sin_from_cos
    from parquet_trivalent_ring import trig_ball

    used = sum(map(angle, labels))
    if used >= 2:
        return False
    if used < 1 or len(labels) == 1:
        return True
    if len(arb_folds) != len(labels)-1:
        raise ValueError("one fold per internal ray required")
    c, s = trig_ball(labels[0])
    rays = [(arb(1),arb(0),arb(0)),(c,s,arb(0))]
    for j, x in enumerate(arb_folds, 1):
        previous, u = rays[-2:]
        v = tuple((z-c*y)/s for z,y in zip(previous,u))
        normal = tuple(y/s for y in cross(previous,u))
        c, s = trig_ball(labels[j])
        y = sin_from_cos(x)
        rays.append(tuple(c*p+s*(x*q+y*r) for p,q,r in zip(u,v,normal)))
    if _interval_convex(rays) is False:
        return False
    g = dot(rays[0], rays[-1])
    if not (-1 < g and g < 1):
        return None
    budget = 2-used
    pi = arb.pi()
    index = 2*pi/(pi-g.acos())
    uncertain = not index.is_finite()
    if index.is_finite() and index.contains_integer():
        candidate = index.unique_fmpz()
        uncertain = candidate is None or (int(candidate) >= 3 and angle(int(candidate)) < budget)
    denom = 1-g*g
    u, v = rays[0], rays[-1]
    for first, last in product((3,4,5), repeat=2):
        if angle(first)+angle(last) >= budget:
            continue
        p, q = trig_ball(last)[0], trig_ball(first)[0]
        coeff_u, coeff_v = (p-g*q)/denom, (q-g*p)/denom
        mid = tuple(coeff_u*ui+coeff_v*vi for ui,vi in zip(u,v))
        height_sq = (1-dot(mid,mid))/denom
        if height_sq < 0:
            continue
        if not height_sq > 0:
            uncertain = True
            continue
        height = height_sq.sqrt()
        w = tuple(m+height*n for m,n in zip(mid, cross(u,v)))
        valid = _interval_convex([*rays,w])
        if valid is True:
            return True
        if valid is None:
            uncertain = True
    return None if uncertain else False
