"""Prisms and slabs for the sixteen mixed passes preceding B.

The two alternatives proved in early.tex with the local checks in collars.py

* In the prism branch only the 55, 66 and 44 walls can be capped,
  by equal decreases of the width and height. Two capped walls cannot
  share an edge. The 44 floor may first admit one extended band.
* The remaining branch consists of twelve-direction slabs with a
  mixed lower word. Shortening preserves the parquet property through
  the first collapse (possibly a segment). Only a hexagonal upper end
  admits an extra band, alternating rectangular and shrinking panels.

This file enumerates those families and identifies unmarked maps.
The even-run checks below cover 06, 08, 09 and 10. Small integer values are
witnesses after deciding the controls, never bounds on realizations.

Every Z panel is parquet at arbitrary lengths. Trimming small equilateral
tips off its two acute corners leaves an equiangular hexagon. All other
walls are equiangular or carry a T/Z roof on an equiangular piece.
"""

from collections import defaultdict
import csv
from functools import cache
from itertools import product
from pathlib import Path

from flint import arb, ctx, fmpq, fmpz_poly
from flint.types._gr import gr_nf_fmpz_poly_ctx

if __name__ == "__main__":
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parent))

import collars
from maps import canonical


def necklace(w):
    return min(q[i:] + q[:i] for q in (w, w[::-1]) for i in range(len(w)))


def face(v, w):
    return tuple(zip(v, w, strict=True))


T, R, Z = (3,) * 3, (4,) * 4, (3, 3, 6, 6)


# A unit triangle/square dissection in the basis 1,z,z²,z³, z = exp(i*pi/6).
HALF = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 1, 0), (0, -1, 0, 1))
VECTORS = HALF + tuple(tuple(-a for a in d) for d in HALF)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def closed(lengths):
    return not any(sum(a * b for a, b in zip(col, lengths, strict=True)) for col in zip(*VECTORS))


@cache
def tiles(lengths):
    """Subtract positively oriented tile boundaries until nothing remains.

    Equality of the directed chains proves tiling by winding number.
    A failed proposal aborts. It cannot remove a candidate.
    """
    p = (0,) * 4
    boundary = set()
    for d, n in enumerate(lengths):
        for _ in range(n):
            boundary.add((p, d))
            p = add(p, VECTORS[d])
    assert p == (0,) * 4 and boundary
    # The polygon lies in a square of side at most its perimeter. A
    # positive tile has area above 1/3, giving a finite sanity bound.
    bound = 3 * len(boundary) ** 2
    while boundary:
        bound -= 1
        assert bound >= 0
        outgoing = defaultdict(list)
        for p, d in boundary:
            outgoing[p].append(d)
        angle, p, d = min(
            ((k + 6 - j) % 12, q, j)
            for a, k in boundary
            for q in (add(a, VECTORS[k]),)
            for j in outgoing[q]
        )
        assert 2 <= angle <= 5
        n = 4 if angle == 3 else 3
        start = p
        for i in range(n):
            k = (d + i * (12 // n)) % 12
            q = add(p, VECTORS[k])
            if (p, k) in boundary:
                boundary.remove((p, k))
            else:
                reverse = (q, (k + 6) % 12)
                assert reverse not in boundary
                boundary.add(reverse)
            p = q
        assert p == start


def tiled_section(w):
    """The mixed sections on the thirty-degree grid."""
    d, slots = 0, [0]
    for k in w[1:]:
        assert 12 % k == 0
        d += 12 // k
        slots.append(d)
    assert d + 12 // w[0] == 12
    lengths = next(v for v in product(*[(1, 2) if i in slots else (0,) for i in range(12)]) if closed(v))
    tiles(lengths)


# Prism walls. A cap on a rectangle reduces both dimensions by g and
# moves outward by g/sqrt(2). Its terminal rectangle may lose either
# or both dimensions. The panels on the four sides are T or Z.
def profiles(w):
    n = len(w)
    sites = [i for i in range(n) if max(w[i], w[(i + 1) % n]) <= 6]
    assert all(w[i] == w[(i + 1) % n] for i in sites)
    if not sites:
        yield 12, 10, 10, {}, {}
        return
    if 4 not in w:
        # Common height 10, eave 12. A width below, equal to or above
        # the height suffices to witness every possible first collapse.
        # The five pairs (width,decrease) give flat, partial, width
        # lost, height lost, both lost.
        for assignment in product(((10, 0), (10, 1), (9, 9), (11, 10), (10, 10)), repeat=len(sites)):
            widths = {i: s for i, (s, g) in zip(sites, assignment)}
            caps = {i: g for i, (s, g) in zip(sites, assignment) if g}
            if not any((i + 1) % n in caps for i in caps):
                yield 12, 10, 10, widths, caps
        return

    # The two house profiles. The floor width s strictly exceeds the
    # crown u (zero at a point). A second band can leave a terminal
    # height H below the prism height h, including H = 0. Only the weak
    # order of these four quantities matters. Use doubled positive ranks.
    (floor,) = (i for i in sites if w[i] == 4)
    crown = [i for i in sites if w[i] == 6]
    assert len(crown) <= 1
    ranks = (2, 4, 6, 8)
    visited = set()
    for s, u, h, H in product(ranks, ranks if crown else (0,), ranks, (0, *ranks)):
        if u >= s or H > h:
            continue
        widths = {floor: s, **{i: u for i in crown}}
        ends = [(widths[i], H if i == floor else h) for i in sites]
        for decrease in product(*[(0, 1, min(a, b)) if b else (0,) for a, b in ends]):
            form = (H < h, H == 0, tuple((g > 0, g == a, g == b) for g, (a, b) in zip(decrease, ends)))
            if form in visited:
                continue
            visited.add(form)
            yield s, h, H, widths, dict(zip(sites, decrease))


def scale(v, a):
    return tuple(x * a for x in v)


def sub(u, v):
    return tuple(x - y for x, y in zip(u, v, strict=True))


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def outlines(w, s, widths, trig):
    """Make a rectangular or pentagonal core and attach T or Z roofs.

    Each eave adds 60 degrees to 90 or 108. The result is labelled
    12 or 30 respectively. Only a single pentagonal roof needs the
    two remaining 55 wall widths to vary relative to the crown.
    """
    n = len(w)
    m, eave = (5, 30) if 30 in w else (4, 12)
    corners = [i for i, k in enumerate(w) if k in (m, eave)]
    assert len(corners) == m
    roofs = [j for j, i in enumerate(corners) if (i + 1) % n not in corners]
    lengths = [s] * m
    if m == 5 and len(roofs) == 1:
        (j,) = roofs
        # The two 55 walls meet, so at most one needs a prescribed
        # width differing from 10. Use this same width S for both.
        S = next((v for i, v in widths.items() if w[i] == 5 and v != 10), 10)
        B = (2 * S * trig[12][0] - s) / (2 * trig[24][0])
        lengths = [[s, B, S, S, B][(i - j) % 5] for i in range(5)]

    origin = trig[0][1]
    p = (origin, origin)
    vertices = [None] * n
    for j, i in enumerate(corners):
        vertices[i] = p
        d = trig[-j * (120 // m)]
        if j in roofs:
            # Replace an edge by an outward triangular or trapezoidal roof.
            a, b = (i + 1) % n, (corners[(j + 1) % m] - 1) % n
            u = 0 if a == b else widths[a]
            assert (w[a], w[b]) == ((3, 3) if not u else (6, 6))
            rise = (s - u) * trig[20][1]
            q = add(p, scale((-d[1], d[0]), rise))
            vertices[a] = add(q, scale(d, trig[0][0] * (s - u) / 2))
            vertices[b] = add(q, scale(d, trig[0][0] * (s + u) / 2))
        p = add(p, scale(d, lengths[j]))
    if hasattr(origin, "contains"):
        assert all(z.contains(0) for z in p)
        assert all(z > 0 for z in lengths)
    else:
        assert p == (origin, origin)
    assert None not in vertices
    return vertices


def prism(w, profile, trig):
    s, h, H, widths, caps = profile
    outline = outlines(w, s, widths, trig)
    n = len(w)
    vertices = [(*p, trig[0][0] * z) for z in (0, h) for p in outline]
    faces = [face(range(n), w), face(range(n, 2 * n), w)]
    extended = set()
    for i in widths:
        if H < h and w[i] == 4:
            extended.update(((i - 1) % n, (i + 1) % n))
    for i in range(n):
        if i in extended:
            continue
        j = (i + 1) % n
        frame = [i, j, n + j, n + i]
        if i not in widths:
            faces.append(face(frame, R))
            continue
        g = caps.get(i, 0)
        if not g and not (w[i] == 4 and H < h):
            faces.append(face(frame, R))
            continue
        width = widths[i]
        d = scale(sub(outline[j], outline[i]), trig[0][0] / width)
        outward = (-d[1], d[0])
        height = h
        if w[i] == 4 and H < h:
            # Extend the two neighboring walls, keeping them maximal.
            q = scale(outward, (h - H) * trig[20][1])
            frame = []
            for k in (i, j):
                a = add(outline[k], q)
                frame.append(len(vertices))
                vertices.append((*a, trig[0][0] * (h - H) / 2))
            if H:
                for k in (j, i):
                    frame.append(len(vertices))
                    vertices.append((*add(outline[k], q), trig[0][0] * (h + H) / 2))
            else:
                frame += frame[::-1]
            for k, l, t, b in (
                ((i - 1) % n, i, frame[0], frame[3]),
                ((j + 1) % n, j, frame[1], frame[2]),
            ):
                mid, word = ((t, b), (6, 6)) if H else ((t,), (3,))
                faces.append(face((k, l, *mid, l + n, k + n), (4, 12, *word, 12, 4)))
            faces.extend(
                [face((i, j, frame[1], frame[0]), R), face((i + n, j + n, frame[2], frame[3]), R)]
            )
            if not H:
                continue
            height = H
        if not g:
            faces.append(face(frame, R))
            continue
        tip = {}
        rim = []
        base = vertices[frame[0]]
        q = add(base[:2], scale(outward, g * trig[15][0]))
        for x, z in ((g, g), (2 * width - g, g), (2 * width - g, 2 * height - g), (g, 2 * height - g)):
            if (x, z) not in tip:
                tip[x, z] = len(vertices)
                vertices.append((*add(q, scale(d, trig[0][0] * x / 2)), base[2] + trig[0][0] * z / 2))
            rim.append(tip[x, z])
        for a in range(4):
            ring = tuple(dict.fromkeys((frame[a - 1], frame[a], rim[a], rim[a - 1])))
            faces.append(face(ring, T if len(ring) == 3 else Z))
        if len(tip) == 4:
            faces.append(face(rim, R))
    return vertices, faces


def geometry(exact, balls, trig):
    """Exact incidences and squared cosines. Arb proves strict signs."""
    points, faces = exact
    approx, other = balls
    assert faces == other
    for f in faces:
        ids, labels = zip(*f)
        a, b, c = (points[i] for i in ids[:3])
        normal = cross(sub(b, a), sub(c, a))
        assert all(dot(normal, sub(points[i], a)) == 0 for i in ids)
        a, b, c = (approx[i] for i in ids[:3])
        normal = cross(sub(b, a), sub(c, a))
        signs = [dot(normal, sub(p, a)) for i, p in enumerate(approx) if i not in ids]
        assert all(z > 0 for z in signs) or all(z < 0 for z in signs)
        for j, k in enumerate(labels):
            u, v, r = ids[j - 1], ids[j], ids[(j + 1) % len(ids)]
            e = sub(approx[r], approx[v])
            assert all(
                dot(normal, cross(e, sub(approx[i], approx[v]))) > 0 for i in ids if i not in (v, r)
            )
            x, y = sub(points[u], points[v]), sub(points[r], points[v])
            assert dot(x, y) ** 2 == dot(x, x) * dot(y, y) * trig[120 // k][0] ** 2
            if k != 4:
                z = dot(sub(approx[u], approx[v]), sub(approx[r], approx[v]))
                assert z > 0 if k == 3 else z < 0


def prisms(seeds):
    field = gr_nf_fmpz_poly_ctx.new(fmpz_poly.cyclotomic(120))
    powers = [field.gen() ** i for i in range(120)]
    exact = [((v + powers[-i]) / 2, (v - powers[-i]) / (2 * powers[30])) for i, v in enumerate(powers)]
    balls = [(arb.cos_pi_fmpq(fmpq(i, 60)), arb.sin_pi_fmpq(fmpq(i, 60))) for i in range(120)]
    seen = set()
    for w in seeds:
        n = len(w)
        bare = [face(range(n), w), face(range(n, 2 * n), w)]
        bare += [face((i, (i + 1) % n, n + (i + 1) % n, n + i), R) for i in range(n)]
        code = canonical(bare)
        if 30 not in w:
            tiled_section(w)
            seen.add(code)
        for p in profiles(w):
            if not p[3] and 30 not in w:
                continue
            model = prism(w, p, exact)
            c = canonical(model[1])
            if c not in seen:
                geometry(model, prism(w, p, balls), exact)
                seen.add(c)
        assert code in seen
    return seen


# Slabs in twelve directions. The two sections are written (1+x,y)
# and (x,1+y), interleaving 60-degree fans of widths. At shortening
# through first collapse the core is (x,y). The common change is our
# unit of length. A binary mask records only the nonzero widths.
def join(x, y):
    return tuple(a for pair in zip(x, y, strict=True) for a in pair)


def increase(x):
    return tuple(a + 1 for a in x)


def word(widths):
    """Read a corner word from the gaps of a regular direction fan."""
    slots = [i for i, a in enumerate(widths) if a]
    n = len(widths)
    gaps = [(a - slots[i - 1]) % n for i, a in enumerate(slots)]
    if any(not d or 2 * d >= n or n % d for d in gaps):
        return ()
    return tuple(n // d for d in gaps)


def supports(seeds, alphabet):
    masks = list(product((0, 1), repeat=6))

    def allowed(widths):
        w = word(widths)
        return bool(w) and necklace(w) in alphabet

    seen = set()
    for y in masks:
        w = word(join((1,) * 6, y))
        if not w or necklace(w) not in seeds:
            continue
        for x in masks:
            core = join(x, y)
            active = [i for i, a in enumerate(core) if a]
            segment = len(active) == 2 and active[1] - active[0] == 6
            if not (segment or allowed(core)) or not allowed(join(x, increase(y))):
                continue
            key = min(
                tuple(core[(j + s * i) % 12] for i in range(12))
                for j in range(0, 12, 2)
                for s in (-1, 1)
            )
            if key not in seen:
                seen.add(key)
                yield x, y


def witness(mask):
    # This is an existence check. Failure raises, never skips a support.
    # Six-direction closure is the displayed identity of differences.
    return next(
        m
        for m in product(*[(1, 2) if a else (0,) for a in mask])
        if m[0] - m[3] == m[2] - m[5] == m[4] - m[1]
    )


def ring(widths, level):
    # Slots i and i+1 coalesce wherever side i has vanished.
    n = len(widths)
    return [(level, next(j % n for j in range(i, i + n) if widths[j % n])) for i in range(n)]


def cap(row, widths):
    return face([row[i] for i, a in enumerate(widths) if a], word(widths))


def panel(row, other, i, w):
    j = (i + 1) % len(row)
    vertices = tuple(dict.fromkeys((row[i], row[j], other[j], other[i])))
    return face(vertices, T if len(vertices) == 3 else w)


def slabs(x, y):
    """A slab, with all permitted continuations at its upper end.

    For directions u_i = exp(pi*i*sqrt(-1)/6), start the upper walk
    at (1/2,sqrt(3)/2-1) above the lower origin, height sqrt(sqrt(3)-1).
    The horizontal spoke changes by (-1)^(i+1) u_i. The full spokes
    have length one, with projection (-1)^i/2 on u_i. Each panel is
    supported by the parallel support lines of the two sections.
    """
    a, b = witness(x), witness(y)
    lower, upper = join(increase(a), b), join(a, increase(b))
    tiles(lower)
    tiles(upper)
    floor, rim = ring(lower, 0), ring(upper, 1)
    sides = [cap(floor, lower)]
    sides.extend(panel(floor, rim, i, Z if i % 2 == 0 else Z[::-1]) for i in range(12))
    yield canonical([*sides, cap(rim, upper)])
    if any(x):
        return

    # A hexagonal rim can carry one more band with alternating
    # rectangles and shrinking Z/T. Its rise per unit decrease is
    # sqrt(2/3), inward offsets 1/sqrt(3) and 1/(2 sqrt(3)).
    # Both slopes exceed the lower inward slope
    # (1-sqrt(3)/2)/sqrt(sqrt(3)-1), giving strict supporting planes.
    base = rim[1::2]
    widths = increase(b)
    for p in (0, 1):
        # An entire parity shrinks equally. The minimum on a parity
        # occurs precisely at zeros of y, or opposite the zeros on the
        # other parity if this one is full. This holds for *all* b by
        # b0-b3 = b2-b5 = b4-b1. Thus the first collapse has no hidden
        # choices. Double the witness lengths to allow a partial cut.
        for s in (1, 2 * min(widths[p::2])):
            terminal = tuple(2 * v - (s if i % 2 == p else 0) for i, v in enumerate(widths))
            tiles(join((0,) * 6, terminal))
            end = ring(terminal, 2)
            layer = [panel(base, end, i, Z if i % 2 == p else R) for i in range(6)]
            yield canonical([*sides, *layer, cap(end, terminal)])


def even_arms(words):
    """Necessary angular joins for every positive even run of 12s between 6s.

    Use the full post-30 dictionary. Interval overlaps always retain a
    fixed-fold join. The two open endpoints are exact identities in early.tex.
    """
    from fractions import Fraction

    labels = range(3, 13)
    angle = {k: 1 - Fraction(2, k) for k in labels}
    c = {k: arb.cos_pi_fmpq(fmpq(k - 2, k)) for k in labels}
    s = {k: arb.sin_pi_fmpq(fmpq(k - 2, k)) for k in labels}
    pairs = {(k, k) for k in labels}
    for w in words:
        for a, b in zip(w, w[1:] + w[:1]):
            pairs.update(((a, b), (b, a)))
    assert max(j for i, j in pairs if i <= 11) == 12

    def states(f, size):
        for w in product(labels, repeat=size):
            arcs = [angle[i] for i in (f, *w)]
            if 2 * max(arcs) < sum(arcs) < 2:
                yield w

    def d(f, a, b):
        return (c[b] - c[f] * c[a]) / (s[f] * s[a])

    def gap(f, a, b, x, y):
        return (c[f] * c[a] * c[b] + s[f] * (s[a] * c[b] * x + c[a] * s[b] * y)
                + s[a] * s[b] * (((1-x*x)*(1-y*y)).sqrt() - c[f] * x * y))

    fixed = {w: d(12, *w) for w in states(12, 2)}
    assert len(fixed) == 17 and list(states(12, 3)) == [T]
    r = 2 / arb(3).sqrt() - 1
    for w, x in fixed.items():
        matches = [v for v, y in fixed.items() if (w[0], v[0]) in pairs and x.overlaps(y)]
        assert matches == [w]
        if (3, w[0]) in pairs and w not in ((3, 6), (6, 3)):
            assert abs(x) > r

    def arms(a):
        return [(w, x) for w, x in fixed.items() if (a, w[0]) in pairs]

    joins = set()
    for a, b in states(6, 2):
        def ends(i, j):
            x = d(6, i, j)
            # d(6,12,3) = r, an excluded endpoint.
            if (i, 3) in pairs and (i, j) != (12, 3) and not abs(x) > r:
                yield T
            for w, y in arms(i):
                if x.overlaps(y):
                    yield w
        for u, v in product(ends(a, b), ends(b, a)):
            joins.add((u, (a, b), v))

    for a, m, b in states(6, 3):
        for (u, x), (v, y) in product(arms(a), arms(b)):
            if gap(6, a, b, x, y).overlaps(c[m]):
                joins.add((u, (a, m, b), v))
    # If one free arm enters, orient it first. Convexity forces a=b=3.
    # Two free arms give a gap cosine strictly greater than 1/2.
    for v, y in arms(3):
        if v == (3, 6):  # y=-r, same strict lower bound
            continue
        lo = gap(6, 3, 3, -r, y)
        hi = (-1 + 3*y + 3*r*(1+y))/8 + 3*(1-y*y).sqrt()/4
        assert all(lo > c[m] or hi < c[m] for m in (3, 4, 5))

    assert joins == {(w, star, w) for w, star in (
        ((4, 4), (4, 4)), ((5, 4), (5, 5)),
        ((3, 6), T), ((3, 8), (3, 4, 3)), ((3, 10), (3, 5, 3)))}

    def between(x, lo, hi):
        # The degree interval is open. Cosine reverses the inequalities.
        assert arb.cos_pi_fmpq(fmpq(lo, 180)) > x > arb.cos_pi_fmpq(fmpq(hi, 180))

    # Far end of a 33 panel, and apex of a 55 panel.
    for m, lower, cases in ((4, 99, ((4, 61), (12, 8))), (5, 93, ((5, 42),))):
        n = 2*m
        x = d(3, n, 12)
        y = (c[6]*c[3] + s[6]*s[3]*d(12, 3, n) - c[3]*c[m]) / (s[3]*s[m])
        between(c[6]*c[n] + s[6]*s[n]*x, lower, lower+1)
        for j, lo in cases:
            between(gap(3, j, n, y, x), lo, lo+1)
    x = d(5, 6, 5)
    for i, j, lo in ((3, 3, 87), (3, 4, 65), (3, 6, 48), (3, 12, 42),
                     (4, 6, 19), (6, 6, 13), (4, 12, 31)):
        between(gap(5, i, j, x, x), lo, lo+1)
    # A 44 edge face ending in 12 cannot share the far spoke.
    for f, j, lo in ((6, 4, 104), (12, 4, 115), (12, 5, 99)):
        between(c[12]*c[j] + s[12]*s[j]*d(4, j, f), lo, lo+1)

    # Off-base tests on shrinking panels of each band, including a
    # prospective continuation of a dodecagonal rim.
    for f, m, triangles, trapezoids in (
        (12, 6, ((3, 6, 97), (3, 12, 82), (6, 6, 42), (6, 12, 22)), ((6, 111), (12, 85))),
        (12, 5, ((5, 5, 67),), ((5, 123),)),
        (6, 4, ((4, 12, 46),), ((12, 79),)),
    ):
        x = d(3, m, f)
        for i, j, lo in triangles:
            between(gap(3, i, j, x, x), lo, lo+1)
        for j, lo in trapezoids:
            between(c[6]*c[j] + s[6]*s[j]*x, lo, lo+1)
    # At a constant rim the upper pair reverses at each step.
    # A mixed upper rim cannot propagate across a 6--12 edge.
    folds = [[d(f, *w) for w in states(f, 2) if sum(angle[i] for i in w) < 1]
             for f in (6, 12)]
    assert all(not x.overlaps(y) for x, y in product(*folds))
    for values in folds:
        assert all(not x.overlaps(y) for j, x in enumerate(values) for y in values[:j])
    assert d(6, 3, 5) < r


def enumerate_maps(workers=1, *, report=False):
    """Return the union of the sixteen early passes, unmarked."""
    if workers < 1 or not __debug__:
        raise ValueError("use a positive worker count and enable assertions")
    with (Path(__file__).resolve().parent / "input/order.tsv").open(encoding="ascii", newline="") as f:
        words = {
            r["pass_id"]: tuple(map(int, r["word"].split())) for r in csv.DictReader(f, delimiter="\t")
        }
    keys = list(words)
    seeds = [words[k] for k in keys[: keys.index("17-B")]]
    alphabet = set(map(necklace, words.values()))
    with ctx.workprec(192):
        even_arms(list(words.values())[5:])
        arms, pairs, free = collars.check(list(words.values()))
        if report:
            print(f"K: {arms} fixed arms, {len(pairs)} matched pairs")
            for state, blocks, cells in free:
                print(f"  {state}: {cells} cells, {blocks} blocks, no admissible floors")
        result = prisms(seeds)
    nprism = len(result)
    for x, y in supports(set(map(necklace, seeds)), alphabet):
        result.update(slabs(x, y))
    if report:
        print(f"{nprism} prisms and {len(result)-nprism} additional slabs")
    return result


if __name__ == "__main__":
    from collections import Counter
    from reconcile import order, owner

    records = enumerate_maps(report=True)
    keys = order()
    counts = Counter(owner(c, keys) for c in records)
    for name in list(keys.values())[:16]:
        print(f"{name:18} {counts[name]:3d}")
    print(f"Total              {len(records):3d}")
