"""Finite part of the residual odd-face exclusion, in order 11, 9, 7.

Input lemmas: the large-face bound and the trivalent (2n,3,6)
parallel-section theorem for 2n = 22,18,14. We distinguish maximal
facets, so every spherical vertex link is strictly convex. Only
equilateral triangles are ever assigned a fixed shape.
"""

from functools import cache
from itertools import combinations_with_replacement, product

from flint import arb, ctx, fmpq
from b_caps import circles, scale, sub, triangle_ray
from b_surface import (
    Undecided,
    angle,
    ball,
    dot,
    fold_steps,
    quad_domain,
    quad_step,
    sin_from_cos,
    spokes,
    tri_cos,
    trig_ball,
)


def stars(n, labels, length):
    for w in product(labels, repeat=length):
        sectors = tuple(map(angle, (n, *w)))
        if 2 * max(sectors) < sum(sectors) < 2:
            yield w


def adjacent(i, j):
    # The only nonconstant words after the mixed prisms are A, Z, B.
    return i == j or {i, j} == {3, 6}


def reduce_path(path, step):
    # Reversing a proper quadrilateral inverts the transfer.
    return path[:-1] if path and path[-1] == step[::-1] else (*path, step)


def anchored(n, pairs, triples):
    """At a trivalent corner both folds are fixed, so propagate and close."""
    found = set()

    def grow(ring, anchor, path):
        key = n, anchor, tuple((n, state) for state in path)
        try:
            fold = fold_steps(*key, False)
        except Undecided:
            fold = fold_steps(*key, True)
            if fold is None:
                return
            fold = tuple(map(ball, fold))
        if fold is None:
            return
        for p in pairs if len(ring) < n else (ring[0],):
            if not adjacent(ring[-1][-1], p[0]) or not fold[0].overlaps(tri_cos(n, *p, False)):
                continue
            if fold_steps(*key, True)[0] != tri_cos(n, *p, True):
                continue
            if len(ring) == n:
                found.add(ring)
            else:
                grow((*ring, p), p, ())
        if len(ring) < n:
            for t in triples:
                if adjacent(ring[-1][-1], t[0]):
                    grow((*ring, t), anchor, reduce_path(path, t))

    for p in pairs:
        grow((p,), p, ())
    return found


def state(k):
    # A positive k is the single corner M_k. A negative -k starts
    # D_k, followed by its reverse across the forced equal k/k edge.
    return (3, k, 3) if k > 0 else (3, 3, -k)


def readings(w):
    for q in (w, w[::-1]):
        for i in range(len(q)):
            yield q[i:] + q[:i]


def bracelets(n, triples):
    blocks = [t[1] if t[2] == 3 else -t[2] for t in triples if t[0] == 3]
    assert set(triples) == {w for k in blocks for w in (state(k), state(k)[::-1])}
    assert all(abs(k) in (3, 4, 5) and k != -3 for k in blocks)

    def fill(total):
        if total == 0:
            yield ()
        for k in blocks:
            weight = 1 if k > 0 else 2
            if weight <= total:
                for rest in fill(total - weight):
                    yield (k, *rest)

    return sorted({min(readings(w)) for w in fill(n)})


@cache
def budget(labels, known):
    # Empty or one-sector fans require equality. A two-sector fan
    # needs its sum above the gap. No three sectors fit here.
    room = 2 - sum(map(angle, known))
    assert room <= 1
    singles = [((), arb(1)), *(((k,), trig_ball(k)[0]) for k in labels if angle(k) < room)]
    pairs = []
    for i, j in combinations_with_replacement(labels, 2):
        if angle(i) + angle(j) < room:
            c, s = trig_ball(i)
            d, t = trig_ball(j)
            pairs.append(((i, j), c * d - s * t))
    return singles, pairs


def fans(labels, known, gap):
    singles, pairs = budget(labels, known)
    return {w for w, x in singles if gap.overlaps(x)} | {w for w, x in pairs if not gap < x}


def trapezoid(labels, k, g):
    a, b = trig_ball(6)
    c, s = trig_ball(k)
    return fans(labels, (6, k), a * c + b * s * g)


def apex(k, g, sign):
    # The panel is an actual equilateral triangle. Use the upper
    # hemisphere and the two opposite signs at its apex.
    if 1 - g * g > 0:
        return triangle_ray(k, g, sign)
    # A wide enclosure can extend beyond [-1,1].
    c, s = trig_ball(k)
    a, b = trig_ball(3)
    return b * c + a * s * g, sign * (a * c - b * s * g), s * sin_from_cos(g)


def triangle(labels, k, j, g, h):
    return fans(labels, (3, k, j), dot(apex(k, g, 1), apex(j, h, -1)))


def panel(labels, k, j, g, h):
    # A joining edge has two basal 3's. Its panel is T or Z.
    a = (k,) if k > 3 else (3, 6)
    b = (j,) if j > 3 else (3, 6)
    if any(trapezoid(labels, i, g) for i in a) and any(trapezoid(labels, i, h) for i in b):
        return True
    return any(triangle(labels, i, l, g, h) for i, l in product(a, b))


UNIT = arb(0, 1)


def intersect(a, b):
    return a.intersection(b) if a.overlaps(b) else None


@cache
def window(n, k):
    low, high = map(ball, quad_domain(n, state(k)))
    return low.union(high)


@cache
def joint(n, k, j):
    return intersect(window(n, k), window(n, j))


def image(n, k, x):
    # Interval enclosure of the minus root in b_surface.quad_step.
    # At a possible singular denominator we keep the entire range.
    f, s = trig_ball(n)
    a, b = trig_ball(3)
    _, middle, last = state(k)
    c, t = trig_ball(last)
    u = a * f + b * s * x
    norm = 1 - u * u
    if not norm > 0:
        return UNIT
    p = (trig_ball(middle)[0] - u * c) / t
    delta = norm - p * p
    if delta < 0:
        return None
    z = ((a - u * f) * p / s - b * sin_from_cos(x) * delta.nonnegative_part().sqrt()) / norm
    return intersect(z, UNIT)


def orbit(n, w, start):
    x = start
    path = ()
    seen = {path: x}
    hinges = []
    for i, k in enumerate(w):
        x = intersect(x, joint(n, w[i - 1], k))
        if x is None:
            return None
        seen[path] = x
        if k > 0:
            path = reduce_path(path, state(k))
        z = seen.get(path) if k > 0 else None
        if z is None:
            z = image(n, k, x)
        if z is None:
            return None
        left, right = spokes(n, state(k), x, z)
        if k > 0:
            x = z
        else:
            # Reversed second corner returns to x with the same outer hinge.
            right = left
        left, right = intersect(left, UNIT), intersect(right, UNIT)
        if left is None or right is None:
            return None
        hinges.append((left, right))
    return hinges if x.overlaps(start) else None


def mixed(n, labels, w):
    """Disprove cyclic return or some joining panel on each closed cell."""
    if any(joint(n, w[i - 1], k) is None for i, k in enumerate(w)):
        return

    def cost(q):
        path = ()
        depth = 0
        for k in q:
            if k > 0:
                path = reduce_path(path, state(k))
                depth = max(depth, len(path))
        return len(path), depth

    w = min(readings(w), key=cost)
    todo = [(-1, 1, 0)]
    while todo:
        a, b, d = todo.pop()
        start = arb(fmpq(a + b, 2 ** (d + 1)), fmpq(b - a, 2 ** (d + 1)))
        hinges = orbit(n, w, start)
        if hinges is None:
            continue
        if not all(panel(labels, w[i - 1], k, hinges[i - 1][1], hinges[i][0]) for i, k in enumerate(w)):
            continue
        if d == 32:
            raise ArithmeticError(f"Unresolved fold interval {n}, {w}, {start}")
        todo.extend(((2 * a, a + b, d + 1), (a + b, 2 * b, d + 1)))


def junction(labels, x, y, d, pentagon):
    """At a D5-D5 join the two flanking triangles cannot close.

    The joining panel is T, with apex X, flanked by far sectors 3,3.
    At X an additional 3 and 5 are forced. The flanking panels each
    have adjacent 3's. Their other hinge against the basal pentagon
    rules out Z. Therefore three edge-sharing equilateral triangles
    set a common scale. Choose the side W of the additional pentagon.
    """
    assert not trapezoid(labels, 5, pentagon)
    f, s = trig_ball(7)
    a, b = trig_ball(3)
    c = trig_ball(5)[0]
    # X is the origin, the joining triangle has basal vertices (b,+/-a,0).
    w, v = apex(3, d, 1), apex(3, d, -1)
    u = sub(w, (b, a, arb(0)))
    # The basal ray into the pentagon makes angle 5 with u.
    assert not dot((-x * s, -f, -y * s), u).overlaps(c)
    basal = (-x * s, -f, y * s)
    assert dot(basal, u).overlaps(c)
    lower = sub(basal, scale(u, 2 * c))
    # h separates the forced 5,3 sectors at X. Both lifts are tested.
    lifts = circles(w, v, c, a)
    assert lifts is not None and len(lifts) == 2
    for h in lifts:
        upper = sub(h, scale(w, 2 * c))
        assert not fans(labels, (5, 3, 5), dot(lower, upper))


def fixed(n, k, labels, anchors):
    """All blocks have index k. D preserves the exterior fold, M is
    an involution. Since n is odd there are oddly many M's, so the
    fold is symmetric. The transverse coordinates of the basal rays
    and the two rising rays have magnitudes sin(alpha_n/2) and
    sin(alpha_k/2), respectively, giving their cross diagonal below.
    """
    a, b = trig_ball(3)
    f, s = trig_ball(n)
    c, t = trig_ball(k)
    diagonal = a - ((1 - f) * (1 - c)).sqrt()
    x = (diagonal - a * f) / (b * s)
    y = (1 - x * x).sqrt()
    assert quad_step(n, state(k), (x, y), False)[0].overlaps(x)
    if k == 3:
        # An arbitrarily small parallel cut above the base bisects
        # each turn. All 2n new vertices have trivalent star (2n,3,6).
        # The section theorem places all off-base vertices in the
        # opposite plane. Thus each middle panel was a triangle and
        # undoing the cut gives an antiprism or a singly clipped one.
        assert 2 * n in (14, 18, 22)
        return
    z = quad_step(n, state(-k), (x, y), False)[0]
    m = spokes(n, state(k), x, x)[0]
    d, inner = spokes(n, state(-k), x, z)
    # At either end of M the joining panel must be T meeting D,
    # with a single further n-sector at the triangle's apex.
    assert not trapezoid(labels, k, m)
    assert not triangle(labels, k, k, m, m)
    assert not triangle(labels, k, 6, m, d)
    assert triangle(labels, k, 3, m, d) == {(n,)}
    if k == 4:
        # The two remaining edges of the rectangle now meet distinct
        # n-gons. At its last corner the sum is too large, or would
        # force an n-gon with an excluded trivalent corner.
        used = angle(4) + 2 * angle(n)
        if used < 2:
            assert used + angle(3) >= 2
            assert all((4, n) not in r and (n, 4) not in r for r in anchors)
        return
    # M-M is impossible and an alternating M-D cycle has size a
    # multiple of three. At seven we must therefore have a D-D join.
    assert k == 5 and n == 7 and n % 3
    assert all(not trapezoid(labels, i, d) for i in (3, 6))
    assert all(not triangle(labels, i, 6, d, d) for i in (3, 6))
    assert triangle(labels, 3, 3, d, d) == {(3, 5)}
    junction(labels, x, y, d, inner)


def exclude(n, labels):
    pairs = tuple(stars(n, labels, 2))
    triples = tuple(stars(n, labels, 3))
    assert angle(n) + 4 * angle(3) > 2
    anchors = anchored(n, pairs, triples)
    assert anchors == {(p,) * n for p in pairs if p[0] == p[1] and p[0] in (4, 5)}
    if ((5, 5),) * n in anchors:
        # Each rising edge has the same 5,5 at both ends. Its far
        # gap is alpha_n. At the fifth vertex of a side pentagon
        # the two distinct forced n-gons cannot meet.
        assert fans(labels, (5, 5), trig_ball(n)[0]) == {(n,)}
        assert angle(5) + 2 * angle(n) >= 2
    # The rectangular belt gives a translated rim. One flat cap
    # sector supports the whole rim (prism). Otherwise the additional
    # fan sum is strictly between alpha_n and pi. Each eligible pair
    # has one 3. This would match an odd cycle by its 3-edges.
    assert n % 2
    assert {
        p for p in combinations_with_replacement(labels, 2) if angle(n) < sum(map(angle, p)) < 1
    } == {(3, 4), (3, 5)}
    words = bracelets(n, triples)
    indices = set()
    for w in words:
        if len(set(map(abs, w))) == 1:
            indices.add(abs(w[0]))
        else:
            mixed(n, labels, w)
    for k in sorted(indices):
        fixed(n, k, labels, anchors)
    return {
        "trivalent_pairs": len(pairs),
        "quadrivalent_triples": len(triples),
        "anchored_rings": len(anchors),
        "quadrivalent_bracelets": len(words),
        "section_order": 2 * n,
        "outside_standard_families": 0,
    }


def verify():
    """Successive exclusions leave {3,4,5,6,8,10,12,16,20}."""
    if not __debug__:
        raise RuntimeError("The exclusion checks require assertions.")
    labels = (*range(3, 13), 16, 20)
    summary = {}
    with ctx.workprec(192):
        for n in (11, 9, 7):
            summary[str(n)] = exclude(n, labels)
            labels = tuple(k for k in labels if k != n)
    return summary
