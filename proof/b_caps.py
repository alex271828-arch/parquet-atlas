"""Pass B angular bases with largest label eight, twelve, sixteen or twenty.

The octagon has either an anchored fold, a closed curve of folds, or
isolated exceptional folds. For larger faces replace the forced collar
by its planar section and exhaust the caps. The same angle alphabet and
shared edge search are used as for the decagon.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache, cmp_to_key
from itertools import combinations, combinations_with_replacement, permutations, product
from math import ceil, prod
from typing import NamedTuple

import numpy as np
from flint import arb, ctx, fmpq, fmpq_mpoly_ctx, fmpq_poly, fmpz_poly
from reduction import (
    CoreTopology,
    dart_actions,
    insert_bevels,
    polygons_code,
    suppress,
    wheels,
)
from reduction import sites as bevel_sites

from b_surface import (
    CATALOGUE,
    COMPLEX,
    OCTAGON,
    REAL,
    B,
    IncompatiblePanels,
    IntervalSurface,
    Invalid,
    Surface,
    T,
    Z,
    _frames,
    _interval_convex,
    angle,
    ball,
    belt_symmetries,
    boundary_transfer,
    bracelets,
    c,
    candidate,
    closed_rings,
    cross,
    decode_fold,
    dihedral_counts,
    dot,
    edge_directions,
    encode,
    endpoint,
    first_disk,
    fold_cosine,
    fold_id,
    interval_outer_link,
    layer_spokes,
    layer_word_domains,
    linked_assignments,
    menu,
    neg,
    orbit,
    oriented_stars,
    outer_link,
    pivot,
    quad_domain,
    representatives,
    restricted_gap,
    rotations,
    s,
    sin_from_cos,
    spokes,
    transfer,
    trig,
    trig_ball,
    vector,
)

# Common partitions, rim words and vector arithmetic


class Tip(NamedTuple):
    left_neighbor: int
    left_sector: int
    left_fold: arb
    right_sector: int
    right_fold: arb
    right_neighbor: int


def verify_partition(bins):
    segments = sorted((Fraction(i, n), Fraction(i + 1, n)) for i, n in bins)
    end = Fraction(0)
    for a, b in segments:
        assert a == end and b > a
        end = b
    assert end == 1


def rim_types(panels, corners):
    """Trace each boundary fan in order, retaining IDs for its internal hinges."""
    slots = []
    for i, (panel, corner) in enumerate(zip(panels, corners, strict=True)):
        slots.extend([(corner[1:], 2 * i), (panel[:1:-1], 2 * i + 1)])
    rim = []
    for i, (path, _) in enumerate(slots):
        if len(path) == 1:
            continue
        rim.extend(((a,), ()) for a in path[1:-1])
        labels, ids = [path[-1]], []
        j = i
        while True:
            j = (j + 1) % len(slots)
            following, hinge = slots[j]
            labels.append(following[0])
            ids.append(hinge)
            if len(following) > 1:
                break
        rim.append((tuple(labels), tuple(ids)))
    return rim


M, D = (3, 4, 3), (3, 3, 4)


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def scale(u, r):
    return tuple(a * r for a in u)


def certify_same_root(poly, isolated, exact):
    """Identify a certified real root with a proposed algebraic value."""
    value = REAL(0)
    for coeff in reversed(poly):
        value = value * exact + coeff
    if value != 0:
        raise ArithmeticError("Proposed value is not a root")
    # Both roots lie in the hull. A strict derivative sign there proves
    # identity by Rolle's theorem, even when other roots are nearby.
    hull = isolated.union(ball(exact))
    derivative = arb(0)
    for j in range(len(poly) - 1, 0, -1):
        derivative = derivative * hull + j * poly[j]
    if not (derivative > 0 or derivative < 0):
        raise ArithmeticError("Cannot certify a unique root on the common interval")


def real_roots(polynomial):
    """Yield the original enclosures of all distinct real roots, or stop."""
    for z, _ in polynomial.complex_roots():
        if z.imag.is_zero():
            yield z.real
        elif z.imag.contains(0):
            raise ArithmeticError("Root not separated from the real axis")


# Constructing exact octagonal shells by half-space intersection


CORNERS = tuple(product((-1, 1), repeat=3))
PANELS = tuple(
    tuple(sign if k == axis else 0 for k in range(3)) for axis in range(3) for sign in (-1, 1)
)
EDGES = tuple(n for n in product((-1, 0, 1), repeat=3) if n.count(0) == 1)
TOP, BOTTOM = (0, 0, 1), (0, 0, -1)


def cube_dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def incidence_mask(items, direction, value):
    return sum(1 << j for j, n in enumerate(items) if cube_dot(n, direction) == value)


BORDER = tuple(incidence_mask(EDGES, n, 1) for n in PANELS)
STARS = [(v, incidence_mask(EDGES, v, 2), incidence_mask(PANELS, v, 1)) for v in CORNERS]


def symmetries(cupola):
    for axes in permutations(range(3)):
        for signs in CORNERS:

            def image(n):
                return tuple(signs[i] * n[j] for i, j in enumerate(axes))

            if not cupola or image(TOP) == TOP:
                yield (
                    [PANELS.index(image(n)) for n in PANELS],
                    [EDGES.index(image(n)) for n in EDGES],
                )


def move_mask(mask, permutation):
    return sum(1 << j for i, j in enumerate(permutation) if mask >> i & 1)


NORMALS = np.array((*PANELS, *CORNERS, *EDGES), dtype=np.int64)
TRIPLES = np.array(list(combinations(range(len(NORMALS)), 3)))
cube_a, cube_b, cube_c = NORMALS[TRIPLES].transpose(1, 0, 2)
COFACTORS = np.stack(
    (np.cross(cube_b, cube_c), np.cross(cube_c, cube_a), np.cross(cube_a, cube_b)), axis=1
)
DETERMINANTS = (cube_a * COFACTORS[:, 0, :]).sum(axis=1)


def facet_ring(points, indices, normal):
    """Order the vertices of a strictly convex planar facet by exact comparisons."""
    relative = points[indices] * len(indices) - points[indices].sum(axis=0)
    axis = relative[0]
    xy = np.column_stack((relative @ axis, relative @ np.cross(normal, axis))).tolist()

    def compare(i, j):
        x, y = xy[i]
        u, v = xy[j]
        half = y < 0 or (y == 0 and x < 0)
        other = v < 0 or (v == 0 and u < 0)
        if half != other:
            return 1 if half else -1
        turn = x * v - y * u
        return (turn < 0) - (turn > 0)

    return tuple(int(indices[j]) for j in sorted(range(len(indices)), key=cmp_to_key(compare)))


def angle_word(points, ring):
    corners = points[list(ring)]
    word = []
    for u, v in zip(np.roll(corners, 1, axis=0) - corners, np.roll(corners, -1, axis=0) - corners):
        scalar = int(u @ v)
        square = int(u @ u) * int(v @ v)
        assert square > 0
        if scalar == 0:
            word.append(4)
        elif 4 * scalar**2 == square:
            word.append(3 if scalar > 0 else 6)
        else:
            assert scalar < 0 and 2 * scalar**2 == square
            word.append(8)
    return tuple(word)


def cube_shell(panels, edges):
    """Intersect the chosen supporting half-spaces, in doubled integer coordinates."""
    deep = [n for j, n in enumerate(PANELS) if panels >> j & 1]
    active = [*range(14), *(14 + j for j in range(12) if edges >> j & 1)]
    corner_counts = [sum(cube_dot(n, d) == 1 for d in deep) for n in CORNERS]
    edge_counts = [sum(cube_dot(n, d) == 1 for d in deep) for n in EDGES]
    heights = np.array(
        [100] * 6
        + [300 - (4 * (k + 1) if k else 8) for k in corner_counts]
        + [200 - (4 * k if k else 1) for k in edge_counts]
    )
    use = np.isin(TRIPLES, active).all(axis=1) & (DETERMINANTS != 0)
    det = DETERMINANTS[use]
    numerators = (COFACTORS[use] * heights[TRIPLES[use]][:, :, None]).sum(axis=1)
    numerators *= np.sign(det)[:, None]
    det = np.abs(det)
    inside = (numerators @ NORMALS[active].T <= det[:, None] * heights[active]).all(axis=1)
    nums, den = 2 * numerators[inside], det[inside, None]
    assert np.all(nums % den == 0)
    points = np.unique(nums // den, axis=0)
    faces = []
    for j in active:
        n = NORMALS[j]
        indices = np.flatnonzero(points @ n == 2 * heights[j])
        assert len(indices) >= 3
        ring = facet_ring(points, indices, n)
        faces.append((ring, angle_word(points, ring)))
    return faces, points


def attach_cupola(shell, points, cut):
    faces = list(shell)
    top = PANELS.index(TOP)
    ring, word = faces.pop(top)
    assert word == (8,) * 8
    if np.count_nonzero(points[ring[0]] != points[ring[1]]) != 1:
        ring = ring[1:] + ring[:1]
    # Straight sides bear the triangles. Each consecutive pair of rim
    # vertices on such a side reaches one top vertex in the whole cupola.
    start = len(points)
    upper = [start + (j if cut else j // 2) for j in range(8)]
    for j in range(8):
        k = (j + 1) % 8
        face = tuple(dict.fromkeys((ring[j], ring[k], upper[k], upper[j])))
        word = (4,) * 4 if j % 2 else ((3, 3, 6, 6) if cut else (3,) * 3)
        faces.append((face, word))
    size = 8 if cut else 4
    faces.append((tuple(range(start, start + size)), (size,) * size))
    return faces


CONSTANT = (3, 4, 5, 6, 8, 10, 12, 16, 20)


R = (4,) * 4


def groups():
    for p, a, b in product((T, Z), repeat=3):
        w = (a, b if b == T else (3, 6, 6, 3))
        # Begin/end at rim corners of the two flanking rectangles; all
        # tested rim edges join vertices lying on these three chosen panels.
        rim = rim_types((p, R), w)
        yield "".join("T" if u == T else "Z" for u in (a, p, b)), [rim[-1], *rim[:-1]]


def interval_transfer(face, state, incoming):
    """Recover the exterior ray by two scalar products on the unit sphere."""
    cf, sf = trig_ball(face)
    ca, sa = trig_ball(state[0])
    cb, _ = trig_ball(state[1])
    cc, sc = trig_ball(state[2])
    x, y = incoming
    wx, wy, wz = ca, sa * x, sa * y
    q = cf * wx + sf * wy
    d = 1 - q * q
    radicand = d - cc * cc - cb * cb + 2 * q * cc * cb
    assert d > 0 and radicand > 0
    a, b, h = cc - q * cb, cb - q * cc, radicand.sqrt()
    zx = (a * cf + b * wx - h * sf * wz) / d
    zy = (a * sf + b * wy + h * cf * wz) / d
    zz = (b * wz - h * (cf * wy - sf * wx)) / d
    assert zz > 0 and zy * wz - zz * wy > 0
    return (sf * zx - cf * zy) / sc, zz / sc


def ray_trig(k, exact=False):
    if exact:
        return trig(k, True)
    angle = fmpq(k - 2, k)
    return arb.cos_pi_fmpq(angle), arb.sin_pi_fmpq(angle)


def triangle_ray(k, fold, side, exact=False):
    """Far unit ray of the k-sector across one of the true triangle's two slants."""
    ck, sk = ray_trig(k, exact)
    half, s3 = ray_trig(3, exact)
    return (
        s3 * ck + half * sk * fold,
        side * (half * ck - s3 * sk * fold),
        sk * (1 - fold**2).sqrt(),
    )


def root(x):
    return x.nonnegative_part().sqrt()


def circles(a, b, ca, cb):
    """Unit vectors having prescribed scalar products with a and b."""
    g = dot(a, b)
    den = 1 - g * g
    if not den > 0:
        return None
    n = scale(sub(b, scale(a, g)), 1 / root(den))
    q = (cb - ca * g) / root(den)
    delta = 1 - ca * ca - q * q
    if delta < 0:
        return []
    mid = add(scale(a, ca), scale(n, q))
    off = scale(cross(a, n), root(delta))
    return (add(mid, off), sub(mid, off))


@cache
def cos(k):
    return ball(c(k))


@cache
def sin(k):
    return ball(s(k))


def supports(n, vectors):
    dots = [dot(n, t) for t in vectors]
    return not (any(t > 0 for t in dots) and any(t < 0 for t in dots))


# Inserting the large collar above a complete cap


def edges(ring):
    return zip(ring, ring[1:] + ring[:1])


def cut_antiprism(cap, rim):
    nxt = 1 + max(max(r) for r, _ in cap)
    size = 2 * len(rim)
    lo = tuple(range(nxt, nxt + size))
    result = list(cap)
    for i, (a, b) in enumerate(edges(rim)):
        A, B = lo[2 * i : 2 * i + 2]
        result.append(((a, b, B, A), (3, 3, 6, 6)))
        result.append(((a, A, lo[2 * i - 1]), (3, 3, 3)))
    result.append((lo, (size,) * size))
    return result


def collar_unit(v):
    return scale(v, 1 / dot(v, v).sqrt())


@cache
def collar_frame(rim_size=10):
    # Two incident rim rays span a horizontal, positively oriented plane.
    # P, Q are the two new corners near their common vertex at collar_unit spoke length.
    size = 2 * rim_size
    q = (1 + c(size)) / (2 * s(size))
    h = (REAL(3) / 4 - q * q).sqrt()
    co, si = -c(rim_size), s(rim_size)
    P = (REAL(1) / 2, -q, h)
    Q = (-co / 2 - q * si, si / 2 - q * co, h)
    small = sub(P, Q)
    assert dot(P, P) == 1 and dot(Q, Q) == 1 and dot(small, small) == 1
    # The two end slopes of the connecting edge turn by pi/rim_size.
    assert small == (-c(size), -s(size), REAL(0))
    assert dot(small, (co, -si, REAL(0))) == -c(size)
    return q, h


def verify_geometry(model, cap, rim, augmented):
    """Reconstruct the replacement collar and certify every face support."""
    rim_size = len(rim)
    old = {v for ring, _ in cap for v in ring}
    exact = {v: model[v] for v in old}
    a, b, d = (exact[v] for v in rim[:3])
    normal = cross(sub(b, a), sub(d, b))
    for i, v in enumerate(rim):
        assert dot(normal, sub(exact[v], a)) == 0
        u = sub(exact[rim[i - 1]], exact[v])
        w = sub(exact[rim[(i + 1) % rim_size]], exact[v])
        assert dot(u, w) / (dot(u, u) * dot(w, w)).sqrt() == c(rim_size)
        assert REAL.cmp(dot(cross(u, w), normal), 0) < 0
    coords = {v: tuple(map(ball, p)) for v, p in exact.items()}
    a, b, d = (coords[v] for v in rim[:3])
    positive = collar_unit(cross(sub(b, a), sub(d, b)))
    apex = next(coords[k] for k in old if k not in rim)
    side = dot(positive, sub(apex, a))
    assert side > 0 or side < 0
    down = scale(positive, -1 if side > 0 else 1)
    q, h = map(ball, collar_frame(rim_size))
    denominator = 64
    while any(
        not dot(sub(coords[b], coords[a]), sub(coords[b], coords[a])) > arb(1) / denominator**2
        for a, b in edges(rim)
    ):
        denominator *= 2
    thickness = arb(1) / denominator
    lo = augmented[-1][0]
    for i, (a, b) in enumerate(edges(rim)):
        u = collar_unit(sub(coords[b], coords[a]))
        out = cross(u, positive)
        radial = add(scale(out, q), scale(down, h))
        coords[lo[2 * i]] = add(coords[a], scale(add(scale(u, arb(1) / 2), radial), thickness))
        coords[lo[2 * i + 1]] = add(coords[b], scale(add(scale(u, -arb(1) / 2), radial), thickness))
    tests = 0
    for ring, _ in augmented:
        a, b, d = (coords[v] for v in ring[:3])
        normal = cross(sub(b, a), sub(d, b))
        sides = [dot(normal, sub(p, a)) for v, p in coords.items() if v not in ring]
        assert all(t > 0 for t in sides) or all(t < 0 for t in sides)
        tests += len(sides)
    return dict(
        spoke_length=f"1/{denominator}",
        certified_new_face_corners=sum(len(r) for r, _ in augmented[len(cap) :]),
        strict_support_checks=tests,
    )


# Necessary conditions along the exposed rim


def known_chain(labels, folds):
    c, s = trig_ball(labels[0])
    rays = [(arb(1), arb(0), arb(0)), (c, s, arb(0))]
    for label, d in zip(labels[1:], folds):
        before, u = rays[-2:]
        inward = tuple((a - c * b) / s for a, b in zip(before, u))
        normal = cross(before, u)
        h = sin_from_cos(d) / s
        c, s = trig_ball(label)
        rays.append(tuple(c * a + s * (d * b + h * e) for a, b, e in zip(u, inward, normal)))
    return rays


@cache
def extra_pairs(labels):
    budget = 2 - sum(map(angle, labels))
    return tuple((a, b) for a, b in product((3, 4, 5), repeat=2) if angle(a) + angle(b) < budget)


def sector_menu(labels, folds, *, include_sines=False, finite_labels=None):
    """Enclose both free boundary folds of every strict convex completion.

    None denotes an unbounded or unresolved menu. A pair of labels consuming
    less than a half-turn can leave room for three further sectors.
    """
    if finite_labels is None and len(labels) < 2:
        return None
    budget = 2 - sum(map(angle, labels))
    if finite_labels is None and budget > 1:
        return None
    if budget <= 0:
        return ()
    rays = known_chain(labels, folds)
    if _interval_convex(rays) is False:
        return ()
    u, v = rays[0], rays[-1]
    g = dot(u, v)
    if not (-1 < g and g < 1):
        # Unknown, including an end-ray coincidence.
        return None
    candidates = []
    first_c, first_s = trig_ball(labels[0])
    last_c, last_s = trig_ball(labels[-1])

    def add(a, left, b, right, single, left_ray, right_ray):
        row = (a, left, b, right, single)
        if include_sines:
            ls = dot(left_ray, cross(u, rays[1])) / (trig_ball(a)[1] * first_s)
            rs = dot(rays[-2], cross(v, right_ray)) / (last_s * trig_ball(b)[1])
            row += (ls, rs)
        candidates.append(row)

    # One missing sector joins the two end rays. Its index may be unbounded
    # towards a flat link; a wildcard in such a box cannot cause exclusion.
    if finite_labels is None:
        idx = 2 * arb.pi() / (arb.pi() - g.acos())
        if not idx.is_finite():
            return None
        lo = max(3, int(idx.lower().ceil().unique_fmpz()))
        hi = int(idx.upper().floor().unique_fmpz())
        if budget < 1:
            hi = min(hi, ceil(2 / (1 - budget)) - 1)
        if hi - lo > 50:
            return None
        singles = range(lo, hi + 1)
        pairs = extra_pairs(labels)
    else:
        # Enumerate the finite branches with one or two missing sectors only.
        # The caller must handle stars admitting three or more separately.
        singles = [n for n in finite_labels if len(labels) >= 2 and angle(n) < budget]
        pairs = ((a, b) for a, b in product(finite_labels, repeat=2) if angle(a) + angle(b) < budget)
    for n in singles:
        c, s = trig_ball(n)
        if g.overlaps(c):
            left = (dot(rays[1], v) - first_c * c) / (first_s * s)
            right = (dot(rays[-2], u) - last_c * c) / (last_s * s)
            add(n, left, n, right, True, v, u)
    # Two missing sectors meet at the exterior intersection of their
    # two small circles on the unit sphere.
    denom = 1 - g * g
    if not denom > 0:
        return None
    axis = cross(u, v)
    for a, b in pairs:
        p, ps = trig_ball(b)
        q, qs = trig_ball(a)
        alpha, beta = (p - g * q) / denom, (q - g * p) / denom
        mid = tuple(alpha * ui + beta * vi for ui, vi in zip(u, v))
        hsq = (1 - dot(mid, mid)) / denom
        if hsq < 0:
            continue
        h = hsq.nonnegative_part().sqrt()
        w = tuple(z + h * e for z, e in zip(mid, axis))
        if _interval_convex([*rays, w]) is False:
            continue
        left = (dot(rays[1], w) - first_c * p) / (first_s * ps)
        right = (dot(rays[-2], w) - last_c * q) / (last_s * qs)
        add(b, left, a, right, False, w, w)
    return tuple(candidates)


def known(labels, folds, trig_fn=ray_trig):
    c, s = trig_fn(labels[0])
    zero = c - c
    rays = [(1 + zero, zero, zero), (c, s, zero)]
    for label, hinge in zip(labels[1:], folds):
        a, u = rays[-2:]
        v = [(z - c * b) / s for z, b in zip(a, u)]
        normal = [b / s for b in cross(a, u)]
        c, s = trig_fn(label)
        rise = (1 - hinge**2).sqrt()
        rays.append(tuple(c * b + s * (hinge * d + rise * f) for b, d, f in zip(u, v, normal)))
    return rays


def last_ray(rays, first, last, sign=1, trig_fn=ray_trig):
    u, v = rays[0], rays[-1]
    z = dot(u, v)
    p, q = trig_fn(last)[0], trig_fn(first)[0]
    denom = 1 - z * z
    mid = [((p - z * q) * a + (q - z * p) * b) / denom for a, b in zip(u, v)]
    height = (1 - dot(mid, mid)) / denom
    if isinstance(height, arb) and height < 0:
        return None
    if isinstance(height, arb) and height.contains(0):
        height = abs(height)
        height = height.nonnegative_part()
    return tuple(m + sign * height.sqrt() * n for m, n in zip(mid, cross(u, v)))


def hinge(older, after, left, right, trig_fn=ray_trig):
    a, b = trig_fn(left)
    c, d = trig_fn(right)
    return (dot(older, after) - a * c) / (b * d)


def local_gap(facet, i, j, a, b):
    if facet == "T":
        return dot(triangle_ray(i, a, +1), triangle_ray(j, b, -1))
    return ray_trig(6)[0] * ray_trig(i)[0] + ray_trig(6)[1] * ray_trig(i)[1] * a


def split_pair_possible(x, y):
    """Can two 3+3 selections flank the same horizontal rectangle?

    Only applies to angular types TTT 33/33 and TZT 34/43 with rectangular
    top. Their first ray w lies in the yz plane and w.u=1/2. All the current
    corner-only panels are genuine triangles. An undecidable branch survives.
    """
    h = arb(1) / 2
    H = h, sin(3) * x, sin(3) * root(1 - x * x)
    L = sin(8) * y, -cos(8) * y, root(1 - y * y)
    e = arb(1), arb(0), arb(0)
    r = cos(8), sin(8), arb(0)
    u = sub(L, H)
    rays = circles(e, u, arb(0), h)
    if rays is None:
        return True
    reflect = lambda v: (-v[0], v[1], v[2])
    folds = []
    for w in rays:
        t1 = scale(H, -1)
        ur = reflect(u)
        ttt = supports(cross(u, w), (t1, reflect(t1), ur)) and supports(
            cross(w, ur), (t1, reflect(t1), u)
        )
        tzt = supports(cross(u, w), (t1, e)) and supports(cross(w, e), (t1, u))
        if not ttt and not tzt:
            continue
        lp = sub(w, u)
        t = (dot(lp, r) - h * h) / (1 - h * h)
        if t < -1 or t > 1:
            continue
        # For a boundary face having a 3 at L, its next label is 3 or 6.
        for a, b in ((3, 6), (6, 3), (6, 6)):
            gap = cos(a) * cos(b) + sin(a) * sin(b) * t
            if not gap < maxgap((a, b)):
                return True
        folds.append(t)
    for t in folds:
        for v in folds:
            chain = known_chain((3, 3, 3), (t, v))
            if not dot(chain[0], chain[-1]) < maxgap((3, 3, 3)):
                return True
    return False


WORDS = frozenset(OCTAGON.entries)
ALLOWED = frozenset(CONSTANT)
ADJACENT = {(w[0], w[1]) for w in WORDS}
CLOSED = object()


def fan_menu(word, hs, allowed=ALLOWED, gap_possible=None):
    if gap_possible is not None and not gap_possible(word, hs):
        return ()
    if len(word) > 2:
        rays = known_chain(word, hs)
        if dot(rays[0], rays[-1]).contains(1):
            return CLOSED
    if interval_outer_link(word, hs) is False:
        return ()
    menu = sector_menu(word, hs)
    if menu is None:
        return None
    return tuple(a for a in menu if a[0] in allowed and a[2] in allowed)


def obligations(hinges, *, words=WORDS, allowed=ALLOWED, adjacent=ADJACENT, gap_possible=None):
    @cache
    def local(v):
        w, k = v[:2]
        hs = tuple(hinges[j] for j in k)
        menu = fan_menu(w, hs, allowed, gap_possible)
        if len(v) == 3 and menu is not None and menu is not CLOSED:
            menu = tuple(row for row in menu if len(w) + (1 if row[4] else 2) >= v[2])
        return w, hs, menu

    def entry(fan, n, x, reverse):
        w, hs, menu = fan
        if menu is CLOSED:
            return True
        if reverse:
            w, hs = w[::-1], hs[::-1]
        return interval_outer_link((n,) + w, (x,) + hs) is not False

    def shared(l, r):
        u, v = l[2], r[2]
        if u == () or v == ():
            return False
        if u is CLOSED or v is CLOSED or (u is None and v is None):
            return True
        if u is None:
            return any(entry(l, n, y, True) for a, y, _, _, _ in v for c, n in adjacent if c == a)
        if v is None:
            return any(entry(r, n, x, False) for _, _, a, x, _ in u for n, c in adjacent if c == a)
        return any((b, a) in adjacent and x.overlaps(y) for _, _, a, x, _ in u for b, y, _, _, _ in v)

    @cache
    def fits(left, right):
        return shared(local(left), local(right))

    @cache
    def crown(prev, tip, nxt):
        """Complete one rim vertex and test the opposite end of its new spoke.

        P,V,Q are consecutive rim vertices. With two added sectors their faces
        have words (P,V,W,...) and (W,V,Q,...), where W is the far end of the
        new spoke. If either face is triangular its opposite edge also has to
        fit. All computations use directed rays only. When a zero gap permits
        an identification, abstain from adding sectors at that endpoint.
        """
        p, v, q = map(local, (prev, tip, nxt))
        if v[2] is None or v[2] is CLOSED or p[2] is CLOSED or q[2] is CLOSED:
            return True
        if v[2] == ():
            return False
        r = known_chain(v[0], v[1])
        g = dot(r[0], r[-1])
        for a, hl, b, hr, single in v[2]:

            def extended(f, n, h, prepend):
                w, hs, _ = f
                w, hs = ((n,) + w, (h,) + hs) if prepend else (w + (n,), hs + (h,))
                return w, hs, fan_menu(w, hs, allowed, gap_possible)

            if single:
                for w in words:
                    if w[1] != a:
                        continue
                    l = extended(p, w[0], hl, False)
                    if l[2] == ():
                        continue
                    u = extended(q, w[2], hr, True)
                    if u[2] != () and (len(w) != 3 or shared(l, u)):
                        return True
                continue
            ca, sa = trig_ball(a)
            cb, sb = trig_ball(b)
            middle = (g - ca * cb) / (sa * sb)
            for w in words:
                if w[1] != a:
                    continue
                l = extended(p, w[0], hl, False)
                if l[2] == ():
                    continue
                for z in words:
                    if z[1] != b:
                        continue
                    u = extended(q, z[2], hr, True)
                    if u[2] == ():
                        continue
                    midword = (w[2], z[0])
                    mid = midword, (middle,), fan_menu(midword, (middle,), allowed, gap_possible)
                    if mid[2] == ():
                        continue
                    if len(w) == 3 and not shared(l, mid):
                        continue
                    if len(z) == 3 and not shared(mid, u):
                        continue
                    return True
        return False

    return local, fits, crown


def rim_pass(rim, tests, use_crowns):
    local, fits, crown = tests
    if any(local(v)[2] == () for v in rim):
        return False
    if not all(fits(v, rim[(i + 1) % len(rim)]) for i, v in enumerate(rim)):
        return False
    return not use_crowns or all(
        crown(rim[i - 1], v, rim[(i + 1) % len(rim)]) for i, v in enumerate(rim)
    )


# Exact positive witnesses for completed large caps


def certify_realization(facets, lengths=None):
    """Verify a witness for a closed fan. Omitted lengths mean unit edges.

    Failure here is an error. The angular enumerator makes no hypothesis
    about the lengths of a representative.
    """
    uses = Counter()
    rays = {}
    for face in facets:
        if len(face.ring) != len(face.word) or len(face.ring) != len(set(face.ring)):
            raise ValueError("A labelled facet lacks a simple boundary cycle")
        if not (
            len(set(face.word)) == 1 and len(face.word) == face.word[0] or set(face.word) == {3, 6}
        ):
            raise ValueError("This face word needs a separate parquet dissection proof")
        if sum(Fraction(1, k) for k in face.word) != 1:
            raise ValueError("A face's exterior turns do not add to a full turn")
        normal = vector(face.normal)
        if dot(normal, normal) != 1:
            raise ValueError("Nonunit supporting normal")
        for i, (a, b) in enumerate(zip(face.ring, face.ring[1:] + face.ring[:1])):
            uses[a, b] += 1
            ray = vector(face.directions[i])
            prev = vector(face.directions[i - 1])
            c, s = trig(face.word[i], True)
            if (
                dot(ray, ray) != 1
                or dot(normal, ray) != 0
                or dot(prev, ray) != -c
                or dot(normal, cross(prev, ray)) != s
            ):
                raise ValueError("A framed edge direction disagrees with its labelled corner")
            edge = tuple(sorted((a, b)))
            direction = ray if a < b else neg(ray)
            if rays.setdefault(edge, direction) != direction:
                raise ValueError("The two directions of a shared edge disagree")
    if any(count != 1 or uses[b, a] != 1 for (a, b), count in uses.items()):
        raise ValueError("The directed edges do not pair on a closed surface")
    neighbors = defaultdict(list)
    if lengths is not None and lengths.keys() != rays.keys():
        raise ValueError("Length witness has wrong edge set")
    for (a, b), step in rays.items():
        if lengths is not None:
            length = lengths[a, b]
            if not REAL.gt(length, 0):
                raise ValueError("Nonpositive edge length")
            step = scale(step, length)
        neighbors[a].append((b, step))
        neighbors[b].append((a, neg(step)))
    if len(neighbors) - len(rays) + len(facets) != 2:
        raise ValueError("Incorrect Euler characteristic")
    root = min(neighbors)
    points = {root: (REAL(0),) * 3}
    pending = [root]
    while pending:
        a = pending.pop()
        for b, step in neighbors[a]:
            point = add(points[a], step)
            if b not in points:
                points[b] = point
                pending.append(b)
            elif points[b] != point:
                raise ValueError("A spatial edge cycle fails to close exactly")
    if len(points) != len(neighbors):
        raise ValueError("The terminal surface is disconnected")
    boxes = {v: tuple(map(ball, p)) for v, p in points.items()}
    for face in facets:
        first = face.ring[0]
        normal = vector(face.normal)
        normal_box = tuple(map(ball, normal))
        for v in points:
            if v in face.ring:
                if dot(normal, sub(points[v], points[first])) != 0:
                    raise ValueError("A facet is nonplanar")
            elif not dot(normal_box, sub(boxes[v], boxes[first])) < 0:
                if not REAL.lt(dot(normal, sub(points[v], points[first])), 0):
                    raise ValueError("A vertex fails strict supporting-plane separation")
    return points


# Polynomials for chains of triangular sectors


S = fmpq_mpoly_ctx.get(("u", "v", "k", "r"))
(u, v, k, r) = S.gens()
rel = r * r - 5
half = fmpq(1, 2)
C = {3: half, 4: 0, 5: (1 - r) / 4, 6: -half, 10: -(1 + r) / 4}
GRAM_PAIRS = ((3, 3), (3, 4), (4, 3), (3, 5), (5, 3))


def gram(a, b, c, d, e, f):
    """Determinant of a symmetric 4x4 matrix with unit diagonal, upper triangle abcdef."""
    return (
        1
        - a * a
        - b * b
        - c * c
        - d * d
        - e * e
        - f * f
        + 2 * (a * b * d + a * c * e + b * c * f + d * e * f)
        + a * a * f * f
        + b * b * e * e
        + c * c * d * d
        - 2 * (a * b * e * f + a * c * d * f + b * c * d * e)
    ) % rel


@cache
def end(kind, side, a, b):
    x = (u, v)[side]
    z = 1 - 2 * x * x if kind == "T" else -x
    t = half - x if kind == "T" else -half
    return gram(half, z, C[b], t, k, C[a])


def factors(p):
    assert p
    coeff = p.to_dict()
    assert all(not any(idx[1:]) for idx in coeff)
    single = fmpq_poly([coeff.get((i, 0, 0, 0), 0) for i in range(int(p.degrees()[0]) + 1)])
    return {tuple(map(int, f.coeffs())) for f, _ in single.numer().factor()[1]}


def norm(p):
    return p.resultant(rel, "r")


def single_polynomial(n, z):
    if n == 0:
        return z - 1
    # Twice the cosine of (pi - 2*pi/n) is the negative of the sum of a
    # primitive n-th root with its inverse. FLINT gives that latter minpoly.
    f = fmpz_poly.cos_minpoly(n)
    out = 0
    for cf in reversed(f.coeffs()):
        out = out * (-2 * z) + cf
    return out


def symbolic_gap(kind, a, b, x):
    f = (1 - 4 * x) / 3
    if kind == "Z":
        return -half * C[a] + 3 * f / 4
    # 3- and 6-sectors have the same sine sqrt(3)/2.
    ca, cb = C[a], C[b]
    return (
        3 * (ca + f / 2) * (cb + f / 2) / 4
        - (ca / 2 - 3 * f / 4) * (cb / 2 - 3 * f / 4)
        + 3 * (1 - f * f) / 4
    )


def compatible(a, b):
    return a == b or {a, b} == {3, 6}


# Octagonal rings without a trivalent anchor


SEED = (8,) * 8
LABELS = (3, 4, 5, 6, 8)
CAT = OCTAGON


@cache
def domain(f):
    return quad_domain(8, f)


def belt_rings():
    fans = [f for f in oriented_stars(8, LABELS) if len(f) == 3]

    def match(f, g):
        l, h = domain(f[::-1])
        p, r = domain(g)
        return f[-1] == g[0] and REAL.lt(l, r) and REAL.lt(p, h)

    assert all(6 not in f for f in fans)
    return representatives(closed_rings({f: tuple(g for g in fans if match(f, g)) for f in fans}, 8))


def edge_folds(r, k, initial):
    x = initial
    xs = [None] * 8
    for j in range(8):
        i = (k + j) % 8
        lo, hi = domain(r[i])
        if not (REAL.lt(lo, x) and REAL.lt(x, hi)):
            return
        x = transfer(8, r[i], x)
        xs[i] = x
    if x == initial:
        return tuple(xs)


def quad_spokes(f, x, y):
    a, b, k = f
    return (
        (c(8) * c(k) + s(8) * s(k) * y - c(a) * c(b)) / (s(a) * s(b)),
        (c(8) * c(a) + s(8) * s(a) * x - c(k) * c(b)) / (s(k) * s(b)),
    )


def m_pins():
    e = REAL(1) / 2 - (1 - c(8)).sqrt()
    x = (e - c(8) / 2) / (s(8) * s(3))
    assert transfer(8, M, x) == x
    y = transfer(8, D, x)
    assert transfer(8, D[::-1], y) == x
    g, d = quad_spokes(M, x, x)[0], quad_spokes(D, x, y)[0]
    u, v = -g, -d
    su = (1 - u * u).sqrt()
    sv = (1 - v * v).sqrt()
    assert REAL.lt(s(3) * g, c(8))  # Basal Z impossible
    assert REAL.lt(
        1 - 2 * s(3) ** 2 * g * g, c(4)
    )  # MM triangular: must be single 5 at or below fixed dihedral
    assert REAL.lt(s(3) / 2 * (1 - v) + s(3) * su * sv, c(3))  # MD with 6 impossible
    assert -s(3) / 2 * u * (1 + v) + s(3) * su * sv == c(8)  # MD with 3 forces symmetric dihedral
    # The side of an MM triangle under consideration has equal spoke fold g
    # at both ends, and its apex gap cosine is 1-2*s3^2*g^2.
    h = -((1 - c(5)) / (2 * s(3) ** 2)).sqrt()
    # spoke output of M depends affinely on the basal input, and vice versa.
    t = (h * s(3) * s(4) + c(3) * c(4) - c(8) * c(3)) / (s(8) * s(3))
    other = transfer(8, M, t)
    assert quad_spokes(M, t, other)[1] == h and 1 - 2 * s(3) ** 2 * h * h == c(5)
    return x, t, other


@cache
def octagon_link(labels, ids):
    """Certify the two-sector case first, then enforce the alphabet exactly."""
    folds = tuple(map(decode_fold, ids))
    # For a chain of length at least pi the interval test only returns
    # True for two closing sectors in {3,4,5}, all available here. Shorter
    # chains can be reflected. A single closing sector still needs the
    # exact test, since its label may exceed the residual alphabet.
    with ctx.workprec(128):
        quick = interval_outer_link(labels, tuple(map(ball, folds)))
    if quick is not None:
        return quick
    return outer_link(labels, folds) and restricted_gap(labels, ids, frozenset(LABELS))


def fits(w, cosines):
    return octagon_link(w, tuple(map(fold_id, cosines)))


def local_ends(f):
    """M is a genuine T. Keep either 3 or 6 at its neighboring triangle sector."""
    out = []
    for name, labs, folds in [
        ("T3", (3, 3, 3), (f, f)),
        ("T6", (3, 3, 6), (f, f)),
        ("Z", (3, 6), (f,)),
    ]:
        rs = known(labs, folds)
        z = dot(rs[0], rs[-1])
        rem = 2 - sum(map(angle, labs))
        for b in CONSTANT:
            if angle(b) < rem and z.overlaps(ray_trig(b)[0]):
                out.append((name, (b,), hinge(rs[-1], rs[1], b, 3)))
        for a, b in GRAM_PAIRS:
            if angle(a) + angle(b) >= rem:
                continue
            w = last_ray(rs, a, b)
            if w is not None:
                out.append((name, (a, b), hinge(w, rs[1], b, 3)))
    return out


def far_sixes(f):
    found = set()
    for kind in ("T", "Z"):
        for a, b in product((3, 6), repeat=2):
            if kind == "Z" and (b != 3 or a != 6) or kind == "T" and a == b == 3:
                continue
            z = local_gap(kind, a, b, f, f)
            labs = (a, 3, b) if kind == "T" else (a, 6)
            rem = 2 - sum(map(angle, labs))
            assert rem <= angle(6)
            if z.contains(1):
                found.add((kind, a, b, 0))
            for n in CONSTANT:
                if angle(n) < rem and z.overlaps(ray_trig(n)[0]):
                    found.add((kind, a, b, n))
    return found


def pin():
    # Cardano in the quadratic field. We need one witness, whose
    # polynomial, physical branch and isolating interval are checked below.
    b = -1 - COMPLEX(2).sqrt()
    c = 2 * COMPLEX(2).sqrt() - COMPLEX(5) / 2
    e = -COMPLEX(1) / 2 + COMPLEX(2).sqrt()
    l = c - b * b / 3
    m = 2 * b**3 / 27 - b * c / 3 + e
    z = (-m / 2 + ((m / 2) ** 2 + (l / 3) ** 3).sqrt()) ** (COMPLEX(1) / 3)
    t = z * COMPLEX(-1) ** (COMPLEX(2) / 3)
    y = REAL(t - l / (3 * t) - b / 3)
    r = 1 / REAL(2).sqrt()
    h = REAL(1) / 2
    q = y + h - r
    x = 2 * q / REAL(3).sqrt()
    assert edge_folds((D, D[::-1]) * 4, 0, x) == (y, x) * 4
    return x, y


def root_hinges():
    h = REAL(1) / 2
    ss = s(3)
    yl, yh = domain(D[::-1])
    lo, hi = [(s(8) * y - h * h) / (ss * ss) for y in (yl, yh)]
    assert lo == -1 and REAL.lt(hi, -REAL(63) / 100)
    # At a basal Z the known obtuse and corner-only obtuse sectors allow at
    # most one closing face. Their ray cosine is h²+s3²*g.
    assert [
        n
        for n in LABELS
        if angle(n) < 2 - 2 * angle(6)
        and REAL.lt(h * h + ss * ss * lo, c(n))
        and REAL.lt(c(n), h * h + ss * ss * hi)
    ] == [5]
    # At a T with both obtuse far labels closure without adding any sector
    # would require identical rays. Their transverse components have strict
    # opposite signs because -1/4-3g/4>0 on the full interval.
    assert REAL.gt(-h * h - ss * ss * hi, 0)
    # A single obtuse far label leaves strictly less than 120 degrees.
    # Its squared outer chord is 3/4+9g²/4, strictly above the C3 chord.
    low_chord = ss**2 + 9 * hi**2 / 4
    assert [
        n
        for n in LABELS
        if angle(n) < 2 - 2 * angle(3) - angle(6)
        and REAL.gt(2 - 2 * c(n), low_chord)
        and REAL.lt(2 - 2 * c(n), ss**2 + 9 * lo**2 / 4)
    ] == [4, 5]
    roots = {"Z5": (c(5) - h * h) / (ss * ss)}
    for n in (4, 5):
        g = -((5 - 8 * c(n)) / 9).sqrt()
        assert dot(triangle_ray(6, g, 1, True), triangle_ray(3, g, -1, True)) == c(n)
        roots[f"T{n}"] = g
    assert roots["Z5"] == roots["T4"] and roots["Z5"] != roots["T5"]
    return {"Z5=T4": roots["Z5"], "T5": roots["T5"]}


@cache
def next_labels(prev, at):
    return {w[2] for w in WORDS if w[0] == prev and w[1] == at}


def in_budget(word, folds):
    ans = fan_menu(word, folds)
    if ans is None or ans is CLOSED:
        return ans
    return [r for r in ans if r[0] in LABELS and r[2] in LABELS]


def opposite_end(F, u, v):
    """u,v bound the folds and far corner labels of the two neighbors of F."""
    uk, x = u
    vk, y = v
    if len(F) == 3:
        return in_budget((uk, F[2], vk), (x, y)) != []
    a = in_budget((uk, F[-1]), (x,))
    b = in_budget((F[2], vk), (y,))
    if a == [] or b == []:
        return False
    if len(F) > 4 or a is None or b is None or a is CLOSED or b is CLOSED:
        return True
    return any(
        next_labels(al, br) and aa.overlaps(bb) for _, _, al, aa, _ in a for br, bb, _, _, _ in b
    )


@cache
def neighbor_labels(at):
    return {w[1] for w in WORDS if w[0] == at}


def test_end(rim, hs, p, horiz, reverse):
    """Local transfer from H--L; orient the tip fan's left flank toward L."""
    if horiz is None:
        return None
    if reverse:
        p = p.__class__(
            p.right_neighbor,
            p.right_sector,
            p.right_fold,
            p.left_sector,
            p.left_fold,
            p.left_neighbor,
        )
    lbl, idx = rim
    w = lbl[::-1] if reverse else lbl
    k = tuple(hs[i] for i in (idx[::-1] if reverse else idx))
    Hmen = sector_menu(w, k)
    if Hmen is None:
        return horiz
    Lmen = sector_menu((4, 3, p.left_neighbor), (hs[0], p.left_fold))
    if Lmen is None:
        return horiz
    rays = known_chain(w, k)
    dots = dot(rays[0], rays[-1])
    hfar = []
    for a, ah, b, bh, single in Hmen:
        if (
            (a, b) != (p.left_sector, p.right_sector)
            or not ah.overlaps(p.left_fold)
            or not bh.overlaps(p.right_fold)
        ):
            continue
        if single:
            # The original sector touching the opposite exposed edge is T if
            # a corner triangle, and Z for the short upper edge of a basal Z.
            hfar.append((w[-1], bh))
        else:
            ca, sa = trig_ball(a)
            cb, sb = trig_ball(b)
            m = (dots - ca * cb) / (sa * sb)
            hfar.extend((z, m) for z in next_labels(p.right_neighbor, b))
    faces = [F for F in WORDS if F[0] == p.left_sector and F[1] == p.left_neighbor]
    out = []
    for entry in horiz:
        lab, fold, mode = entry
        for a, ax, b, bx, single in Lmen:
            if mode != ("one" if single else "two") or lab != a or not fold.overlaps(ax):
                continue
            # The end across the rectangle top remains unconstrained here.
            lfar = [(z, bx) for z in neighbor_labels(b)]
            if any(opposite_end(F, u, v) for F in faces for u in hfar for v in lfar):
                out.append(entry)
                break
    return out


def spoke_sides(at_l, at_h, fold, rect, ends):
    """Chain at the far end of H's new edge, contributed by one side."""
    out = []
    for F in WORDS:
        if (F[0], F[1]) != (at_l, at_h):
            continue
        if len(F) > 3 or ends is None:
            out.append(((F[2],), ()))
            continue
        continuation = sector_menu((4, 3, at_l), (rect, fold))
        if continuation is None:
            out.append(((F[2],), ()))
            continue
        for a, ax, b, bx, single in continuation:
            if any(
                lab == a and mode == ("one" if single else "two") and d.overlaps(ax)
                for lab, d, mode in ends
            ):
                out.extend(((z, F[2]), (bx,)) for z in {w[1] for w in WORDS if w[0] == b})
    return out


def ttt_spoke(tip, hinges, p, l, r):
    """Follow the common edge of two sectors completing a TTT apex."""
    word, idx = tip
    folds = tuple(hinges[j] for j in idx)
    top = sector_menu(word, folds)
    if top is None:
        return True
    chain = known_chain(word, folds)
    g = dot(chain[0], chain[-1])
    for a, ax, b, bx, single in top:
        if (
            (a, b) != (p.left_sector, p.right_sector)
            or not ax.overlaps(p.left_fold)
            or not bx.overlaps(p.right_fold)
        ):
            continue
        if single:
            return True
        ca, sa = trig_ball(a)
        cb, sb = trig_ball(b)
        middle = (g - ca * cb) / (sa * sb)
        left = spoke_sides(p.left_neighbor, a, ax, hinges[0], l)
        right = spoke_sides(p.right_neighbor, b, bx, hinges[3], r)
        for lu, lf in left:
            for ru, rf in right:
                if in_budget(lu + ru[::-1], lf + (middle,) + rf[::-1]) != []:
                    return True
                # The neighbors beyond two true triangles may be one face
                # occupying the remaining sector of the three-face link.
                if lf and rf and lu[0] == ru[0]:
                    c0, s0 = trig_ball(lu[0])
                    ca, sa = trig_ball(lu[-1])
                    cb, sb = trig_ball(ru[-1])
                    gap = ca * cb + sa * sb * middle
                    if (
                        gap.overlaps(c0)
                        and lf[0].overlaps((cb - ca * c0) / (sa * s0))
                        and rf[0].overlaps((ca - cb * c0) / (sb * s0))
                    ):
                        return True
    return False


def equilateral_spoke(x, y, *, allow_paired_pentagons=True):
    """Symmetric TTT tip with 3,3 covers at H and at both rectangle ends."""
    h = arb(1) / 2
    zero = arb(0)
    H = h, sin(3) * x, sin(3) * root(1 - x * x)
    L = sin(8) * y, -cos(8) * y, root(1 - y * y)
    u = sub(L, H)
    reflect = lambda v: (-v[0], v[1], v[2])
    ur = reflect(u)
    r = cos(8), sin(8), zero
    # Resolve the symmetric small-circle intersection directly in the yz plane.
    d = 1 - u[0] * u[0]
    if not d > 0:
        return True
    z0 = h * u[1] / d
    z1 = h * u[2] / d
    k = (d - h * h).nonnegative_part().sqrt() / d
    candidates = [(zero, z0 + k * u[2], z1 - k * u[1]), (zero, z0 - k * u[2], z1 + k * u[1])]
    for w in candidates:
        before = (scale(H, -1), reflect(scale(H, -1)))
        if not supports(cross(u, w), before + (ur,)) or not supports(cross(w, ur), before + (u,)):
            continue
        # F is T or Z. The outgoing direction at L is independent of its shape.
        lp = sub(w, u)
        spokes = circles(lp, r, h, h)
        if spokes is None:
            return True
        old = (scale(u, -1), scale(L, -1), r, lp)
        ss = [z for z in spokes if supports(cross(lp, z), old) and supports(cross(r, z), old)]
        # Each F supplies 6 at W when it is Z. As a triangle it also brings
        # to W the known adjacent upper sector at L, of label 3 or 6 at W.
        sides = [((6,), u, None)]
        for z in ss:
            for j in (3, 6):
                out = sub(z, scale(lp, h + cos(j)))
                sides.append(((3, j), out, j))
        if not ss:
            continue
        for a, lv, j in sides:
            for b, rv, t in sides:
                end = reflect(rv)
                # Beyond two triangles the two next sectors can be the same facet.
                if j and j == t and dot(lv, sub(ur, w)).contains(1) and dot(end, sub(u, w)).contains(1):
                    return True
                budget = 2 - sum(map(angle, a + b))
                if budget <= 0:
                    continue
                g = dot(lv, end)
                if g.contains(1):
                    return True
                for n in LABELS:
                    if angle(n) >= budget or not g.overlaps(cos(n)):
                        continue
                    if allow_paired_pentagons or n != 5 or a != b or a != (3, 3):
                        return True
                    # F is triangular and its neighbor G on LW has 3 at
                    # both ends. A pentagon C occurs between the two G faces
                    # at W. Carry its direction along the edge pointing to P.
                    cap = sub(end, scale(lv, 2 * cos(5)))
                    if not dot(cap, scale(lp, -1)) < -h:
                        return True  # G=Z at P
                    gz = dot(cap, r)
                    if gz.contains(1) or gz.overlaps(h):
                        return True  # horizontal Z at P
                    # G=T and the horizontal facet K is triangular. At its
                    # apex P the opposite flank contributes a second G and a
                    # pentagon. Distinct pentagons exceed the angle budget.
                    # Coincident pentagons leave exactly a single 60° wedge.
                    z = add(lv, lp)
                    if dot(cap, sub(r, z)).overlaps(h):
                        return True
    return False


@cache
def maxgap(known):
    left = 2 - sum(map(angle, known))
    sums = [0] + [
        q
        for i in range(1, 4)
        for v in combinations_with_replacement(LABELS, i)
        if (q := sum(map(angle, v))) < left
    ]
    q = max(sums)
    if q >= 1:
        return arb(-1)
    return arb.cos_pi_fmpq(fmpq(q.numerator, q.denominator))


def continue_in_plane(previous, outgoing, current_label, next_label):
    """Outgoing edge after traversing outgoing to the next facet corner."""
    return sub(
        scale(
            sub(previous, scale(outgoing, cos(current_label))),
            sin(next_label) / sin(current_label),
        ),
        scale(outgoing, cos(next_label)),
    )


def possible_horiz(x, y, cap, at_l, horizontal, mode, seed=8):
    h = arb(1) / 2
    one, zero = arb(1), arb(0)
    H = h, sin(3) * x, sin(3) * root(1 - x * x)
    L = sin(seed) * y, -cos(seed) * y, root(1 - y * y)
    e = one, zero, zero
    r = cos(seed), sin(seed), zero
    u = sub(L, H)
    tips = circles(e, u, cos(cap), h)
    if tips is None:
        return True
    for w in tips:
        if not supports(cross(e, w), (scale(H, -1), u)) or not supports(cross(u, w), (scale(H, -1), e)):
            continue
        # Q is at the far end of the first cap edge Hw. U is the far end
        # of the free edge at L of the panel F on HL. They coincide for T.
        cap_q = sub(e, scale(w, 2 * cos(cap)))
        lp = sub(w, scale(u, h + cos(at_l)))
        options = []
        if mode == "one":
            if dot(lp, r).overlaps(cos(horizontal)):
                options = [(horizontal, r)]
        else:
            for near in LABELS:
                if sum(map(angle, (4, 3, at_l, near, horizontal))) >= 2:
                    continue
                inter = circles(lp, r, cos(near), cos(horizontal))
                if inter is None:
                    return True
                old = (scale(u, -1), scale(L, -1), r, lp)
                options.extend(
                    (near, z)
                    for z in inter
                    if supports(cross(lp, z), old) and supports(cross(r, z), old)
                )
        for F in WORDS:
            if F[:2] != (3, at_l):
                continue
            qlabel = F[-1]
            f_q = sub(u, scale(w, h + cos(qlabel)))
            if dot(cap_q, f_q) < maxgap((cap, qlabel)):
                continue
            for near, z in options:
                for X in WORDS:
                    if X[0] != near:
                        continue
                    j = X[1]
                    far = continue_in_plane(z, lp, near, j)
                    if len(F) == 3:
                        if not dot(far, cap_q) < maxgap((cap, 3, j)):
                            return True
                    else:
                        f_u = continue_in_plane(scale(u, -1), lp, at_l, F[2])
                        if not dot(far, f_u) < maxgap((F[2], j)):
                            return True
    return False


def tztest(x, y, p, q, l, r, seed=8):
    cap = p.right_sector
    if cap != q.left_sector or cap not in (4, 5) or p.left_sector != 3 or q.right_sector != 3:
        return l, r
    if l is None or r is None:
        return l, r

    def keep(entries, k):
        kept = []
        for entry in entries:
            label, hinge, mode = entry
            if not possible_horiz(x, y, cap, k, label, mode, seed):
                continue
            if k == 6 and label == 3 and mode == "one" and far_triangle(x, y, cap, seed):
                entry = FarTriangle(entry)
            kept.append(entry)
        return kept

    return keep(l, p.left_neighbor), keep(r, q.right_neighbor)


class FarTriangle(tuple):
    """A horizontal 3 which forces G to have a 3 at its next corner."""


def far_triangle(x, y, cap, seed=8):
    # F has sectors (3,6,6,3) once a 6 at Q is impossible. Then its
    # two rays at U are -w and w-u. A 6 of G at U has its other ray r.
    # The 6,6 link permits at most one further sector, strictly below 120.
    h = arb(1) / 2
    H = h, sin(3) * x, sin(3) * root(1 - x * x)
    L = sin(seed) * y, -cos(seed) * y, root(1 - y * y)
    e = arb(1), arb(0), arb(0)
    u = sub(L, H)
    rays = circles(e, u, cos(cap), h)
    if rays is None:
        return False
    for w in rays:
        if not supports(cross(e, w), (scale(H, -1), u)) or not supports(cross(u, w), (scale(H, -1), e)):
            continue
        cap_q = sub(e, scale(w, 2 * cos(cap)))
        if not dot(cap_q, u) < maxgap((cap, 6)):
            return False
    projection = h + cos(seed) * h + sin(seed) * sin(3) * x
    gap_cosines = [arb(1), *(cos(i) for i in LABELS if angle(i) < 2 - 2 * angle(6))]
    return not projection.contains(0) and all(not projection.overlaps(cosine) for cosine in gap_cosines)


# Octagonal rings with a trivalent anchor


N = 8

ANCHOR_LABELS = frozenset((3, 4, 5, 6, 8))
FANS = oriented_stars(N, sorted(ANCHOR_LABELS))
BUDGET = OCTAGON


@cache
def window(f):
    if len(f) == 2:
        t = fold_cosine(N, *f)
        return t, t
    return quad_domain(N, f)


def match(a, b):
    l, h = window(a[::-1])
    p, q = window(b)
    if l == h and p == q:
        return l == p
    return REAL.lt(l, q) and REAL.lt(p, h)


def hinges(r):
    j = next(i for i, v in enumerate(r) if len(v) == 2)
    x = initial = window(r[j])[0]
    out = [None] * N
    for k in range(N):
        i = (j + k) % N
        f = r[i]
        l, h = window(f)
        if len(f) == 2:
            if l != x:
                return None
            x = window(f[::-1])[0]
        else:
            if not REAL.lt(l, x) or not REAL.lt(x, h):
                return None
            x = transfer(N, f, x)
        out[i] = fold_id(x)
    return tuple(out) if x == initial else None


def firstlayers(row):
    i, r = row
    ring = tuple(map(tuple, r))
    panels, wedges = layer_word_domains(ring, BUDGET)
    assert all(set(w) <= ANCHOR_LABELS for domains in (panels, wedges) for ws in domains for w in ws)
    spokes = layer_spokes(SEED, ring)
    group = belt_symmetries(SEED, ring)

    results = {
        min(orbit(item, group)) for item in linked_assignments(ring, panels, wedges, spokes, fits)
    }
    return dict(id=i, raw=prod(len(ws) for ws in (*panels, *wedges)), layers=sorted(results))


# Isolating the parameter in the all-triangle ring


Q = (3, 3, 3)


def polynomials(n=N, labels_allowed=LABELS):
    def central(t):
        return gram(half, half - v, t, half, half - u, half)

    if n == 6:
        h = central(-half)
    elif n == 8:
        z = central(0)
        lin = (central(1) - central(-1)) * half
        h = (z + (central(1) + central(-1) - 2 * z) * half * half) ** 2 - lin**2 * half
    elif n == 10:
        h = central(C[10])
    else:
        raise ValueError(n)
    polys = set()
    pairs = list(product(("T", "Z"), GRAM_PAIRS))
    for (t, (a, b)), (q, (i, j)) in product(pairs, repeat=2):
        if b != j:
            continue
        eq = end(t, 0, a, b).resultant(end(q, 1, i, j), "k") % rel
        polys.update(factors(norm(eq.resultant(h, "v") % rel)))
    for kind in ("T", "Z"):
        for a, b in product((3, 6), repeat=2):
            labels = (a, 3, b) if kind == "T" else (a, 6)
            free = 2 - sum(map(angle, labels))
            for q in (0, *(k for k in labels_allowed if angle(k) < free)):
                f = single_polynomial(q, symbolic_gap(kind, a, b, u))
                polys.update(factors(f))
                g = single_polynomial(q, symbolic_gap(kind, a, b, v))
                eq = g.resultant(h, "v")
                polys.update(factors(norm(eq % rel) if n == 10 else eq))
    return polys


def isolate(n=N, labels_allowed=LABELS, *, check_root=None):
    mid = (1 - c(n)) / 2
    slope = s(n) * s(3)
    bound = ball(-c(n))
    lo, hi = quad_domain(n, Q)
    assert lo == -hi and (mid + c(n)) / slope == hi and (mid - 1) / slope == lo
    pols = polynomials(n, labels_allowed)
    checked = 0
    possible = []
    for co in sorted(pols):
        for z in real_roots(fmpz_poly(list(co))):
            if z < bound or z > 1:
                continue
            if z.overlaps(bound):
                certify_same_root(co, z, -c(n))
                continue
            if z.contains(1):
                certify_same_root(co, z, REAL(1))
                continue
            checked += 1
            x = (ball(mid) - z) / ball(slope)
            y = interval_transfer(n, Q, (x, (1 - x * x).sqrt()))[0]
            other = ball(mid) - ball(slope) * y
            g, h = (1 - 4 * z) / 3, (1 - 4 * other) / 3
            far = [sorted(q for q in far_sixes(t) if q[-1] in (0, *labels_allowed)) for t in (g, h)]
            pairs = {
                (a, p, b, q)
                for a, p, i in local_ends(g)
                for b, q, j in local_ends(h)
                if set(p + q) <= set(labels_allowed) and compatible(p[-1], q[-1]) and i.overlaps(j)
            }
            if pairs or any(far):
                if check_root is not None:
                    check_root(co, z, pairs, far)
                # Carry the original isolating ball into the rim test. No
                # rounded root identifier or second root selection is needed.
                possible.append(dict(poly=co, u=z, pairs=sorted(pairs), far=far))
    return dict(
        polynomials=len(pols),
        physical_isolants=checked,
        local=possible,
    )


# Alternating rings and boundary conditions near exceptional folds


PATH = {"T": (3,), "Z": (6, 6), "S": (4, 4), "H": (6, 6, 6, 6), "G": (3, 3)}


def prepared():
    x, y = map(ball, pin())
    h = arb(1) / 2
    o = arb(0)
    e = (arb(1), o, o)
    H = h, sin(3) * x, sin(3) * root(1 - x * x)
    L = sin(8) * y, -cos(8) * y, root(1 - y * y)
    u = sub(L, H)
    w = o, -y, L[2]
    r = cos(8), sin(8), o
    p = sub(w, u)
    ref = lambda v: (-v[0], v[1], v[2])
    rot = lambda v: (-v[1], v[0], v[2])
    pairs = {
        "L": (scale(u, -1), p, 3),
        "C": (e, w, 4),
        "R": (ref(u), ref(w), 3),
        "G": (ref(r), ref(p), 6),
    }
    normals = {k: scale(cross(a, b), 1 / sin(l)) for k, (a, b, l) in pairs.items()}
    assert all(dot(v, v).contains(1) for v in normals.values())
    # Distinct edges of the second disk carry distinct facet planes. A
    # coincidence with an earlier opposite face could only add local tests.
    upper = []
    for n in normals.values():
        for j in range(4):
            upper.append(n)
            n = rot(n)
    assert all(dot(a, b) < 1 for j, a in enumerate(upper) for b in upper[:j])
    trans = [("G", "L"), ("L", "C"), ("C", "R"), ("L", "R"), ("R", "G")]
    ids = {t: i for i, t in enumerate(trans)}
    hs = [-dot(normals[a], rot(normals[b]) if (a, b) == ("G", "L") else normals[b]) for a, b in trans]
    return ids, tests(hs)


def upper_rim(stations, flanks, rect, ids):
    faces = []
    for i, st in enumerate(stations):
        faces.append(("L", flanks[2 * i]))
        if st == "Z":
            faces.append(("C", "S"))
        faces.extend((("R", flanks[2 * i + 1]), ("G", rect[i])))
    rim = []
    for i, (side, kind) in enumerate(faces):
        path = PATH[kind]
        if len(path) < 2:
            continue
        rim.extend(((a,), ()) for a in path[1:-1])
        labs = [path[-1]]
        hs = []
        j = i
        while True:
            m = (j + 1) % len(faces)
            s, k = faces[m]
            hs.append(ids[faces[j][0], s])
            labs.append(PATH[k][0])
            if len(PATH[k]) > 1:
                break
            j = m
        rim.append((tuple(labs), tuple(hs)))
    return rim


lo, hi = domain(D)
STATIONS = [(name, r) for name, r in groups() if name in ("TTT", "TZT")]


@cache
def ends(t):
    x = lo + (hi - lo) * t.numerator / t.denominator
    return ball(x), ball(boundary_transfer(8, D, x))


def dimer_menu(l, f):
    m = sector_menu(l, f)
    return None if m is None else [p for p in m if p[0] in LABELS and p[2] in LABELS]


def tip_choices(v, hs):
    ls, ks = v
    choices = dimer_menu(ls, tuple(hs[j] for j in ks))
    if choices is None:
        return None
    result = []
    for a, p, b, q, sg in choices:
        ends = (
            {(w[0], w[2]) for w in WORDS if w[1] == a}
            if sg
            else product({x for x, y in ADJACENT if y == a}, {y for x, y in ADJACENT if x == b})
        )
        result.extend(Tip(l, a, p, b, q, r) for l, r in ends)
    return result


def horizontal(hinge, lab, fold, ceiling):
    m = dimer_menu((4, 3, lab), (hinge, fold))
    if m is None:
        return None
    return [(a, p, "one" if one else "two") for a, p, _, _, one in m if not p > ceiling]


def edge_match(l, r):
    return (
        l is None
        or r is None
        or any(
            (p[0], q[0]) in ADJACENT
            and p[1].overlaps(q[1])
            and not (isinstance(p, FarTriangle) and isinstance(q, FarTriangle))
            for p in l
            for q in r
        )
    )


def options(i, n, details=False):
    x, y = [a.union(b) for a, b in zip(ends(Fraction(i, n)), ends(Fraction(i + 1, n)))]
    h, r = spokes(8, D, x, y)
    hs = r, h, h, r
    _, _, crown = tests(hs)
    ceiling = -y
    result = []
    for name, rim in STATIONS:
        gap = 1 - 2 * (arb(1) / 4 - 3 * h / 4) ** 2 if name == "TTT" else (3 * h - 1) / 4
        if gap < ball(c(30)):
            continue
        if not all(crown(l, v, r) for l, v, r in zip(rim, rim[1:], rim[2:])):
            continue
        left = tip_choices(rim[1], hs)
        right = left if name == "TTT" else tip_choices(rim[-2], hs)
        if left is None or right is None:
            result.append((name, None, None, None, None))
            continue
        pairs = (
            [(p, p) for p in left]
            if name == "TTT"
            else (
                (p, q)
                for p in left
                for q in right
                if p.right_sector == q.left_neighbor
                and p.right_neighbor == q.left_sector
                and p.right_fold.overlaps(q.left_fold)
            )
        )
        for p, q in pairs:
            l = horizontal(hs[0], p.left_neighbor, p.left_fold, ceiling)
            r = horizontal(hs[3], q.right_neighbor, q.right_fold, ceiling)
            if l and r:
                l = test_end(rim[1], hs, p, l, False)
                r = test_end(rim[-2], hs, q, r, True)
            if name == "TZT" and l and r:
                l, r = tztest(x, y, p, q, l, r)
            if (
                name == "TTT"
                and p.left_sector == p.right_sector == p.left_neighbor == p.right_neighbor == 3
                and not gap.overlaps(ball(c(3)))
                and l
                and r
                and all(a == 3 and mode == "two" for a, _, mode in l + r)
                and not equilateral_spoke(x, y)
            ):
                continue
            if l != [] and r != [] and (name != "TTT" or ttt_spoke(rim[1], hs, p, l, r)):
                result.append((name, p, q, l, r))
    edges = [
        {j for j, (_, _, _, b, _) in enumerate(result) if edge_match(a, b)} for _, _, _, _, a in result
    ]
    valid = []
    for i, one in enumerate(edges):
        reaches = one
        for j in range(3):
            reaches = {b for a in reaches for b in edges[a]}
        if i in reaches:
            valid.append(i)
    if (
        valid
        and not (1 - 2 * (arb(1) / 4 - 3 * h / 4) ** 2).overlaps(ball(c(3)))
        and all(
            name == "TTT"
            and pp is not None
            and pp.left_neighbor == pp.left_sector == pp.right_neighbor == pp.right_sector == 3
            and ll
            and rr
            and all(a == 3 and mode == "two" for a, _, mode in ll + rr)
            for name, pp, _, ll, rr in [result[i] for i in valid]
        )
        and not equilateral_spoke(x, y, allow_paired_pentagons=False)
    ):
        valid = []
    if not details:
        return [(result[i][0]) for i in valid]
    return [result[i] for i in valid]


def cover_job(job):
    i, n, maximum = job
    leaves = []
    unresolved = []
    stack = [(i, n)]
    with ctx.workprec(160):
        while stack:
            i, n = stack.pop()
            if not options(i, n):
                leaves.append((i, n))
            elif n == maximum:
                unresolved.append((i, n))
            else:
                stack.extend(((2 * i, 2 * n), (2 * i + 1, 2 * n)))
    return leaves, unresolved


def cosine_pin(label):
    g = (1 - 4 * ((1 - c(label)) / 2).sqrt()) / 3
    y = (s(3) ** 2 * g + c(3) ** 2) / s(8)
    return boundary_transfer(8, D[::-1], y), y


def equation(x, y, c8, s8, s3):
    # Reflected corner triangle rays u,u' at H differ only in the first
    # coordinate. The new ray w bisecting the two 60 degree sectors
    # has w_x=0. At the rectangle station the third ray of that face
    # points along w-u. Its scalar product with r=(c8,s8,0) equals c8.
    h = x * 0 + 1
    h = h / 2
    sx = (1 - x * x).sqrt()
    sy = (1 - y * y).sqrt()
    ux = s8 * y - h
    uy = -c8 * y - s3 * x
    uz = sy - s3 * sx
    wy = (c8 + c8 * ux + s8 * uy) / s8
    p = h - uy * wy
    return p * p - uz * uz * (1 - wy * wy)


def derivative(x, y):
    h = arb(1) / 2
    c8, s8, s3 = cos(8), sin(8), sin(3)
    sx, sy = root(1 - x * x), root(1 - y * y)
    # Differentiate H.L=1/2 to obtain dy/dx on the physical branch.
    gx = -c8 * y * s3 - s3 * x * sy / sx
    gy = s8 * h - c8 * x * s3 - s3 * sx * y / sy
    assert not gy.contains(0)
    yp = -gx / gy
    ux, uy, uz = s8 * y - h, -c8 * y - s3 * x, sy - s3 * sx
    dx, dy, dz = s8 * yp, -c8 * yp - s3, -y * yp / sy + s3 * x / sx
    wy = (c8 + c8 * ux + s8 * uy) / s8
    dw = c8 * dx / s8 + dy
    p = h - uy * wy
    return -2 * p * (dy * wy + uy * dw) - 2 * uz * dz * (1 - wy * wy) + 2 * uz * uz * wy * dw


def symmetric_fold():
    return -s(16) / ((1 - c(16)) * REAL(3).sqrt())


def isolant():
    # p=s3*x, b=s8*y, d=sqrt(2), w_y = 1/2-p-d/2 for the single 6.
    R = fmpq_mpoly_ctx.get(("p", "b", "d"))
    p, b, d = R.gens()
    h = fmpq(1, 2)
    G = (3 * h * h - p * p) * (1 - 2 * b * b) - (h - (h + p) * b) ** 2
    ux, uy = b - h, b - p
    wy = h - p - h * d
    E = (h - uy * wy) ** 2 - (1 - ux * ux - uy * uy) * (1 - wy * wy)
    univ = E.resultant(G, "b").resultant(d * d - 2, "d")
    values = univ.to_dict()
    assert all(not any(e[1:]) for e in values)
    poly = fmpq_poly([values.get((i, 0, 0), 0) for i in range(univ.degrees()[0] + 1)]).numer()
    lower = ends(Fraction(CENTER.start, BOX_COUNT))[0] * sin(3)
    upper = ends(Fraction(CENTER.stop, BOX_COUNT))[0] * sin(3)
    found = []
    factors = []
    for fac, _ in poly.factor()[1]:
        factors.append(list(map(int, fac.coeffs())))
        for z in real_roots(fac):
            if z < lower or z > upper:
                continue
            if not (z > lower and z < upper):
                raise ArithmeticError("Root not separated from a window endpoint")
            pp = pin()[0] * s(3)
            certify_same_root(factors[-1], z, pp)
            assert lower < ball(pp) < upper
            found.append(pp)
    assert len(found) == 1
    pp = found[0]
    xx = pp / s(3)
    yy = boundary_transfer(8, D, xx)
    bb = s(8) * yy
    w = REAL(1) / 2 - pp - REAL(2).sqrt() / 2
    ux, uy = bb - REAL(1) / 2, bb - pp
    assert (REAL(1) / 2 - uy * w) ** 2 == (1 - ux * ux - uy * uy) * (1 - w * w)
    return (
        xx,
        yy,
        dict(
            factors=factors,
            root_parameter=float(ball(pp)),
            fold=float(ball(xx)),
            domain=[CENTER.start, CENTER.stop, BOX_COUNT],
        ),
    )


# Numerical subdivision parameters, not an input list of candidates.
# check_all proves coverage of the entire parameter interval. The two
# isolated boxes are checked by fixed(), and the central block by upper().
BOX_COUNT = 2**19
CENTER = range(26916, 26922)


def station_modes(i):
    x, y = [a.union(b) for a, b in zip(ends(Fraction(i, BOX_COUNT)), ends(Fraction(i + 1, BOX_COUNT)))]
    h = arb(1) / 2
    H = h, sin(3) * x, sin(3) * root(1 - x * x)
    L = sin(8) * y, -cos(8) * y, root(1 - y * y)
    e = arb(1), arb(0), arb(0)
    u = sub(L, H)
    reflect = lambda v: (-v[0], v[1], v[2])
    ur = reflect(u)
    prev = scale(H, -1)
    # Both admissible stations require w_x=0 and w.u=1/2. Check that
    # only one of their two circle intersections supports either station.
    vectors = circles(e, u, arb(0), h)
    assert vectors is not None
    possible = []
    for w in vectors:
        ttt = supports(cross(u, w), (prev, reflect(prev), ur)) and supports(
            cross(w, ur), (prev, reflect(prev), u)
        )
        tzt = supports(cross(u, w), (prev, e)) and supports(cross(w, e), (prev, u))
        if ttt or tzt:
            possible.append(w)
    assert len(possible) == 1
    for name, p, q, l, r in options(i, BOX_COUNT, True):
        assert p is not None and q is not None and l and r
        lab = lambda v: (v.left_neighbor, v.left_sector, v.right_sector, v.right_neighbor)
        if name == "TTT":
            assert lab(p) == lab(q) == (3, 3, 3, 3)
        else:
            assert name == "TZT" and lab(p) == (3, 3, 4, 4) and lab(q) == (4, 4, 3, 3)
        assert all((a, k) in {(6, "one"), (3, "two")} for a, _, k in l + r)
    assert not split_pair_possible(x, y)


# Extending an octagonal rim by forced folds


PAIRS = sorted({w[:2] for w in WORDS})
# Reuse the pass-8 geometry. All forms of B are admitted from the outset.
assert WORDS == {w for j in ANCHOR_LABELS for w in BUDGET.corner_words(j)}
assert WORDS <= {w for j in ANCHOR_LABELS for w in CATALOGUE.corner_words(j)}


def tests(hinges):
    return obligations(hinges, words=sorted(WORDS), allowed=ANCHOR_LABELS, adjacent=PAIRS)


def rim(panels, corners):
    """Ordered exposed chains, with the spoke fold preceding each fan sector.

    A triangle over a base edge identifies its two upper vertices. A triangle
    touching only a base corner has an edge joining the two upper vertices.
    """
    slots = []
    for i, (panel, corner) in enumerate(zip(panels, corners, strict=True)):
        if corner:
            slots.append((corner[1:], 2 * i))
        slots.append((panel[:1:-1], 2 * i + 1))
    vertices = []
    for i, (path, _) in enumerate(slots):
        if len(path) == 1:
            continue
        vertices.extend(((z,), ()) for z in path[1:-1])
        labels, ids = [path[-1]], []
        j = i
        while True:
            j = (j + 1) % len(slots)
            following, hinge = slots[j]
            labels.append(following[0])
            ids.append(hinge)
            if len(following) > 1:
                break
        vertices.append((tuple(labels), tuple(ids)))
    assert vertices
    return vertices


def extend(ring, ids, layers):
    """Unbounded walk of all surviving disks. A free edge set is reported."""
    counts = Counter()
    answers, unresolved = {}, []
    frames = _frames(ring, ids, SEED)
    for e, b in layers:
        layer = dict(edge_words=e, corner_words=b)
        try:
            start = encode(first_disk(layer, frames, SEED))
        except (IncompatiblePanels, Invalid):
            counts["invalid_layer"] += 1
            continue
        stack = [start]
        while stack:
            fs = stack.pop()
            counts["nodes"] += 1
            try:
                skin = IntervalSurface(fs)
            except Invalid:
                counts["invalid"] += 1
                continue
            if not skin.starts:
                assert len(skin.rays) - len(skin.halfedges) // 2 + len(fs) == 2
                faces = [(f.ring, f.word) for f in fs]
                answers[polygons_code(faces)] = faces
                counts["closed"] += 1
                continue
            move = pivot(skin, False, words=WORDS)
            if move is None:
                counts["free"] += 1
                assert fs == start
                unresolved.append((e, b))
                continue
            edge, options = move
            if not options:
                counts["empty"] += 1
            stack.extend(skin.advance(edge, option) for option in options)
    return counts, answers, unresolved


# Collecting the anchored angular bases and their cores


# Largest label 8. Enumerate reduced angular fans before developing cores.
#
# The first phase uses no PP list or PP closure search. The optional replay of
# the separate continuous-ring exclusion is on the original uncontracted link,
# where it is known. No such ring contributes to any base in this pass.
#
# The only incomplete reduced disk is the alternating Z,R crown. At each foot
# of a wall junction the sectors 3,4 can only change by splitting a 3434.
# That requires scaled interior fold cosine -1/2, whereas the 468 at the top
# forces -sqrt(2)/2. Thus the crown persists in every realization above this
# base. Replace it by the octagonal section using the crown lemma.
# This retains B and decreases the number of faces.
#
# If the search missed a least such PP, every octagon in its base would have
# to be an open crown. Its smaller parent has one of our direct bases. Each
# such base admits only bevel insertions on 8--8 edges, and at least one is
# required for B. No inserted bevel can touch the replacement seat, since its
# 4,6 at a corner plus the new crown's 3,4 would make 360 degrees. Thus some
# bevel on two other octagons survives. No new 66 pair or wheel is introduced
# by reattachment (the seam sees only 33 or 44 and the parent has no P).
# Suppressing that bevel produces adjacent octagons, contradicting all crowns.


def rings():
    """The exact anchored octagon rings, without writing a belt catalogue."""
    graph = {f: tuple(g for g in FANS if (f[-1], g[0]) in PAIRS and match(f, g)) for f in FANS}
    words = representatives(closed_rings(graph, 8))
    assert len(words) == dihedral_counts(graph, 8)["up_to_dihedral"]
    unanchored = [w for w in words if all(len(f) == 3 for f in w)]
    assert set(unanchored) == set(belt_rings())
    for w in words:
        if any(len(f) == 2 for f in w) and hinges(w) is not None:
            yield w


def reduced():
    """Only the unreduced local patterns I, II and III are forbidden."""
    raw, free = set(), []
    with ctx.workprec(224):
        for i, ring in enumerate(rings(), 1):
            layers = firstlayers((i, ring))["layers"]
            if not layers:
                continue
            spokes = layer_spokes(SEED, ring)
            test = tests(tuple(ball(x) for pair in spokes for x in pair))
            frames = _frames(ring, hinges(ring), SEED)
            for e, b in layers:
                if not rim_pass(rim(e, b), test, True):
                    continue
                layer = dict(edge_words=e, corner_words=b)
                try:
                    root = encode(first_disk(layer, frames, SEED))
                except (IncompatiblePanels, Invalid):
                    continue
                stack = [root]
                while stack:
                    fs = stack.pop()
                    try:
                        s = IntervalSurface(fs)
                    except Invalid:
                        continue
                    if bad(s):
                        continue
                    if not s.starts:
                        assert len(s.rays) - len(s.halfedges) // 2 + len(fs) == 2
                        raw.add(polygons_code([(f.ring, f.word) for f in fs]))
                        continue
                    move = pivot(s, False, words=WORDS)
                    if move is None:
                        assert fs == root
                        free.append((e, b))
                        continue
                    edge, options = move
                    stack.extend(s.advance(edge, option) for option in options)
    ((edges, corners),) = free
    assert corners == ((),) * 8
    assert edges in (((4,) * 4, (6, 6, 3, 3)) * 4, ((6, 6, 3, 3), (4,) * 4) * 4)
    return raw


def shells():
    """Independent exact realizations of the bases, using no optional bevels.

    Mark cube panels up to symmetry. A corner with j marked incident panels
    starts with 3 + (# mandatory incident bevels) - j sides and can have
    at most 6 - j after optional bevels. Five is attainable iff j <= 1.
    For a cupola the opposite panel alone can be marked. Keep it either
    way and try both the full and the truncated cupola.
    """
    for cupola in (False, True):
        group = list(symmetries(cupola))
        choices = (0, 1 << PANELS.index(BOTTOM)) if cupola else range(64)
        for mark in choices:
            if mark != min(move_mask(mark, g) for g, _ in group):
                continue
            if all((mark & fan).bit_count() > 1 for _, _, fan in STARS):
                continue
            forced = 0
            for i, border in enumerate(BORDER):
                if mark >> i & 1:
                    forced |= border
            shell, points = cube_shell(mark, forced)
            for cut in (False, True) if cupola else (False,):
                fs = attach_cupola(shell, points, cut) if cupola else shell
                yield polygons_code(fs)


def sites(code):
    """Check the hypotheses of the crown induction and the bevel rule."""
    t = CoreTopology(code)
    assert 5 not in t.label
    assert not any(sorted(t.label[d] for d in f) == [3, 6, 6, 6, 6] for f in t.faces)
    for star in t.stars:
        assert sorted(t.label[d] for d in star) in (
            [3, 8, 8],
            [4, 6, 8],
            [3, 3, 4, 8],
            [3, 4, 4, 4],
        )
    edges = bevel_sites(code)
    assert edges == [d for d, e in enumerate(t.twin) if d < e and t.label[d] == t.label[e] == 8]
    at = {t.vid[j]: d for d in edges for j in (d, t.twin[d])}
    assert len(at) == 2 * len(edges)
    acute = [tuple(t.vid[d] for d in f if t.label[d] == 3) for f in t.faces]
    assert any(
        q
        and sum(v not in at for v in q) <= 1
        and len({at[v] for v in q if v in at}) == sum(v in at for v in q)
        for q in acute
    )
    return t, edges, at, acute


def cores(code):
    """Bevel a subset independently. Keep exactly one acute tip on some face.

    The supplied shells have strict realizations. A sufficiently shallow
    bisector cut at the disjoint 388 ends inserts a rectangle and clips
    equilateral tips, exactly as at the 3,10,10 ends in the decagon case.
    No 5 occurs, hence no further ordinary opening is possible.
    """
    t, edges, at, acute = sites(code)
    actions = [{d: at[t.vid[g[d]]] for d in edges} for g in dart_actions(t)]
    visited, result = set(), set()
    for mask in range(1 << len(edges)):
        selected = frozenset(d for j, d in enumerate(edges) if mask >> j & 1)
        if selected in visited:
            continue
        visited.update(frozenset(g[d] for d in selected) for g in actions)
        if any(sum(at.get(v) not in selected for v in q) == 1 for q in acute):
            c = insert_bevels(code, sorted(selected))
            assert c not in result
            result.add(c)
    return result


def bad(s):
    """An already complete occurrence of I, II or III."""
    horns = set()
    for f in s.facets:
        if f.word[0] not in (3, 6):
            continue
        for i, a in enumerate(f.ring):
            if f.word[i - 1] == f.word[i] == 6:
                b = f.ring[i - 1]
                if (a, b) in horns:
                    return True
                horns.add((b, a))
    for f in s.facets:
        if f.word[0] == 4:
            vals = []
            for j, b in enumerate(f.ring):
                a = f.ring[j - 1]
                if (b, a) not in s.halfedges:
                    break
                g = s.facets[s.halfedges[b, a][0]]
                x, y = g.word[g.ring.index(b)], g.word[g.ring.index(a)]
                vals.append(x if x == y else -1)
            if (
                len(vals) == 4
                and vals[:2] == vals[2:]
                and 6 in vals
                and any(k in vals for k in (5, 8, 10))
                and all(len(s.rays[v]) == 3 for v in f.ring)
            ):
                return True
        if f.word[0] == 5 and all(3 <= len(s.rays[v]) <= 4 for v in f.ring):
            if set(f.ring).intersection(v for v, w in s.starts):
                continue
            if all(
                sorted(g.word[g.ring.index(v)] for g in s.facets if v in g.ring)
                in ([5, 6, 6], [3, 3, 5, 5])
                for v in f.ring
            ):
                if all(
                    len(s.rays[v]) == 3
                    or all(
                        s.facets[s.halfedges[a, b][0]].word[
                            s.facets[s.halfedges[a, b][0]].ring.index(v)
                        ]
                        == 3
                        for a, b in ((v, f.ring[j - 1]), (f.ring[(j + 1) % 5], v))
                    )
                    for j, v in enumerate(f.ring)
                ):
                    return True
    return False


# Closing all three cases of continuous folds


def exceptional():
    """Check all M rings and the two pins with a trapezoidal corner in D^4."""
    rows = []
    pins = m_pins()
    groups = belt_rings()
    assert ((T,) * 8) in groups and (D, D[::-1]) * 4 in groups
    assert all(M in ring or ring in ((T,) * 8, (D, D[::-1]) * 4) for ring in groups)
    cases = [(r, edge_folds(r, r.index(M), x)) for r in groups if M in r for x in pins]
    for g in root_hinges().values():
        y = (s(3) ** 2 * g + c(3) ** 2) / s(8)
        x = transfer(8, D[::-1], y)
        r = (D, D[::-1]) * 4
        xs = edge_folds(r, 0, x)
        assert xs == (y, x) * 4
        cases.append((r, xs))
    for r, xs in cases:
        if xs is None:
            continue
        sf = tuple(quad_spokes(f, xs[i - 1], xs[i]) for i, f in enumerate(r))
        domains = layer_word_domains(r, CAT)
        # Only 3,3 can occur at the seed and the adjacent rectangle in D^4.
        if M not in r:
            edges, corners = domains
            corners = [
                tuple(w for w in ws if w[1 if r[i][0] == 4 else -1] == 3)
                for i, ws in enumerate(corners)
            ]
            domains = edges, corners
        ls = linked_assignments(r, *domains, sf, fits)
        if M not in r:
            group = belt_symmetries(SEED, r)
            ls = sorted({min(orbit((e, b), group)) for e, b in ls if any(6 in w for w in b)})
        else:
            ls = list(ls)
        check = tests(tuple(ball(x) for pair in sf for x in pair))
        valid = [v for v in ls if rim_pass(rim(*v), check, True)]
        row = dict(kind="M" if M in r else "D", layers=len(ls), rim=len(valid))
        if valid:
            st, models, free = extend(r, tuple(map(fold_id, xs)), valid)
            assert not models and not free
            row["nodes"] = st["nodes"]
        rows.append(row)
    return rows


def uniform(tests, rim, extend):
    """Rebuild the elimination polynomials and check every isolated root."""
    table = isolate()
    survived = 0
    for row in table["local"]:
        u = row["u"]
        x = (ball((1 - c(8)) / 2) - u) / ball(s(8) * s(3))
        y = interval_transfer(8, T, (x, (1 - x * x).sqrt()))[0]
        xs = (x, y) * 4
        hs = sum((spokes(8, T, xs[i - 1], xs[i]) for i in range(8)), ())
        check = tests(hs)
        if not any(row["far"]):
            ls = [(e, (T,) * 8) for e in product([T, Z], repeat=8)]
        else:
            # No triangular corner panel. Every corner panel must contribute
            # a 6 next to a panel of one parity. Only a Z can take two of them.
            assert not row["pairs"] and sum(map(bool, row["far"])) == 1
            (far,) = [side for side in row["far"] if side]
            assert all(a != b for _, a, b, _ in far)
            if not any(k == "Z" for k, _, _, _ in far):
                continue
            # Either parity is cheap enough. Include both to make the
            # convention on the ascending hinges immaterial.
            ls = []
            for h in (0, 1):
                opts = [[T, Z] if i % 2 != h else [Z] for i in range(8)]
                b = tuple((3, 3, 6, 6) if i % 2 == h else (3, 6, 6, 3) for i in range(8))
                ls.extend((e, b) for e in product(*opts))
        valid = [v for v in ls if rim_pass(rim(*v), check, True)]
        if valid:
            x0 = symmetric_fold()
            u0 = (1 - c(8)) / 2 - s(8) * s(3) * x0
            certify_same_root(row["poly"], u, u0)
            assert transfer(8, T, x0) == x0
            assert valid == [((T,) * 8, (T,) * 8)]
            st, models, free = extend((T,) * 8, (fold_id(x0),) * 8, valid)
            assert not free and all(
                all(sorted(w) != [3, 6, 6, 6, 6] for _, w in f) for f in models.values()
            )
            survived += 1
    assert survived == 1
    return dict(
        polynomials=table["polynomials"],
        roots=table["physical_isolants"],
        local=len(table["local"]),
        layers=survived,
        maps=len(models),
    )


def fixed(i, label, extend):
    """Replay the derivative and exact value check without reading an archive."""
    n = BOX_COUNT
    (row,) = options(i, n, True)
    st, p, q, l, r = row
    assert st == "TTT" and p == q
    xx, yy = cosine_pin(label)
    lo, hi = domain(D)
    t = (xx - lo) / (hi - lo)
    assert REAL.lt(i, t * n) and REAL.lt(t * n, i + 1)
    if label == 6:
        assert p.left_sector == p.right_sector == 6
    else:
        assert (p.left_neighbor, p.left_sector, p.right_sector, p.right_neighbor) == (3, 3, 3, 3)
        assert len(l) == len(r) == 1 and l[0][0] == r[0][0] == 8 and l[0][2] == r[0][2] == "one"
        x, y = [a.union(b) for a, b in zip(ends(Fraction(i, n)), ends(Fraction(i + 1, n)))]
        h = (sin(8) * y - arb(1) / 4) / (arb(3) / 4)
        assert not (1 - 2 * (arb(1) / 4 - 3 * h / 4) ** 2).overlaps(cos(3))
        assert not (sin(8) * y - arb(1) / 2).contains(0)
        assert not derivative(x, y).contains(0)
        assert equation(xx, yy, c(8), s(8), s(3)) == 0
    stats, models, free = extend(
        (D, D[::-1]) * 4, tuple(map(fold_id, (yy, xx) * 4)), [((R, T) * 4, (T,) * 8)]
    )
    assert not models and not free
    return stats["nodes"]


def upper():
    """All possible flanks and all 66-rooted panels at the square pin."""
    for i in CENTER:
        station_modes(i)
    x, y, _ = isolant()
    assert tuple(pin()) == (x, y)
    assert ends(Fraction(min(CENTER), BOX_COUNT))[0] < ball(x)
    assert ball(x) < ends(Fraction(max(CENTER) + 1, BOX_COUNT))[0]
    PATH.update(U=(3, 6, 6), V=(6, 3, 6), W=(6, 6, 3))
    assert {PATH[k] for k in "HGUVW"} == {w[2:] for w in WORDS if w[:2] == (6, 6)}
    ids, (local, edge, crown) = prepared()
    counts = Counter()
    for st in bracelets():
        for fl in product("TZ", repeat=8):
            for rg in product("HGUVW", repeat=4):
                rim = upper_rim(st, fl, rg, ids)
                counts["assignments"] += 1
                if any(local(a)[2] == () for a in rim):
                    continue
                counts["vertex"] += 1
                assert fl == ("T",) * 8 and rg == ("G",) * 4
                if any(not edge(a, rim[(i + 1) % len(rim)]) for i, a in enumerate(rim)):
                    continue
                counts["edge"] += 1
                forced = [local(a)[2] for a in rim]
                assert all(len(rows) == 1 and rows[0][4] for rows in forced)
                labels = tuple(rows[0][0] for rows in forced)
                assert labels in (R, (8,) * 8)
    assert counts["edge"] == 2
    return dict(counts)


def check_all():
    assert set(ADJACENT) == {w[:2] for w in WORDS}
    uniform_stats = uniform(tests, rim, extend)
    short = exceptional()
    leaves, rest = [], []
    for i in range(64):
        excluded, active = cover_job((i, 64, BOX_COUNT))
        leaves.extend(excluded)
        rest.extend(active)
    verify_partition(leaves + rest)
    assert sorted(rest) == [(i, BOX_COUNT) for i in (9173, *CENTER, 31306)]
    return dict(
        uniform=uniform_stats,
        finite=short,
        excluded_boxes=len(leaves),
        windows=len(rest),
        fixed_nodes=[fixed(9173, 5, extend), fixed(31306, 6, extend)],
        upper=upper(),
    )


# The large caps


def cap_bracelets(size):
    return sorted({min(rotations(x) | rotations(x[::-1])) for x in product((T, Z), repeat=size)})


def start(k, bracelet):
    """Attach the alternating panels to the temporary section face."""
    m = 2 * len(bracelet)
    base = (m,) * m
    zero, one = REAL(0), REAL(1)
    normal, first = (zero, zero, -one), (one, zero, zero)
    dirs = edge_directions((normal, first), base)
    facets = encode([(tuple(range(m)), base, normal, dirs)])
    panels = [w for x in bracelet for w in (x, (k,) * k)]
    for i, w in enumerate(panels):
        skin, e = Surface(facets), (i, (i + 1) % m)
        d = fold_id(fold_cosine(m, w[0], k if i % 2 == 0 else 3))
        addition = candidate(skin, e, d, w)
        assert addition is not None
        facets = skin.advance(e, addition)
    return facets


def cap_options(skin, e, words):
    a, b = endpoint(skin.starts[e], True), endpoint(skin.ends[e], False)
    if a is None and b is None:
        return None
    # The new panel traverses e backwards. An unbounded endpoint contributes
    # no constraint. The other supplies a finite set of possible folds.
    folds = {h for _, h in (a if a is not None else b)}
    return [
        x
        for h in sorted(folds)
        for w in words
        if (a is None or (w[1], h) in a)
        and (b is None or (w[0], h) in b)
        and (x := candidate(skin, e, h, w)) is not None
    ]


# Direct angular bases for largest label n = 12, 16 or 20.
#
# The rim star before replacing the collar by its section is 3333k, k=4,5.
# No contraction, disappearing wheel or disappearing rectangle meets that
# star. The large collar itself has no reduction. Reductions above the
# section therefore preserve the seam and commute with replacing the collar
# by C_(n/2). A cap panel meeting the rim at 33 remains T or Z since those
# are the only words with this pair. Its alternating neighbour C_k persists.
# Thus the same initial bracelets cover the reduced angular caps, even if
# the uncut lengths of a reduced cap do not close. Their strict spherical
# fans suffice for the edge walker.
#
# After reduction a possible B must either be present or require at least
# one inverse site. Sufficiency is verified separately when developing the bases.


def doubled_six(facets):
    """Reduction I is forced as soon as two opposite 66 sides meet."""
    seen = set()
    for f in facets:
        for j, b in enumerate(f.ring):
            if f.word[j - 1] == f.word[j] == 6:
                a = f.ring[j - 1]
                if (b, a) in seen:
                    return True
                seen.add((a, b))
    return False


def potential(t, code):
    """Necessary condition using only the unchanged base."""
    if any(tuple(t.label[d] for d in f) in rotations(B) for f in t.faces):
        return True
    for star in t.stars:
        w = tuple(t.label[d] for d in star)
        if w == (3,) * 5 or (len(w) == 4 and w[0:2] == w[2:4] and 3 in w and max(w) <= 5):
            return True
    return bool(bevel_sites(code))


def certify_base(s, cap, full, k):
    """Check the uncut base fan and every local model needed in its inverses.

    The spherical triangle k66 has two equal sides of cosine u and a
    third side of cosine v. Each alternating 3k3k cell is exactly two such
    triangles with their v sides identified. In the C20 base the five
    rhombus normals surround a regular 33333 apex. The unit north pole is
    strictly interior (positive sum) and makes five more 566 triangles.
    Each radial side now has another 566 triangle on its far side, so
    their union has the same alternating model. All five old and five
    new contacts thus admit the model diagonal.
    """
    fs = s.facets
    metric = certify_realization(fs)
    verify_geometry(metric, cap, fs[0].ring, full)
    u, v = -fold_cosine(6, k, 6), -fold_cosine(6, 6, k)
    stars = Counter()
    for p, rays in s.rays.items():
        if p in fs[0].ring:
            continue
        sect = [(f.word[f.ring.index(p)], vector(f.normal)) for f in fs if p in f.ring]
        word = tuple(sorted(label for label, _ in sect))
        stars[word] += 1
        if word == (3, 3, k, k):
            a, b = [r for label, r in sect if label == 3]
            assert dot(a, b) == v
            assert all(dot(r, m) == u for label, m in sect if label == k for r in (a, b))
        elif word == (5, 6, 6):
            a, b = [r for label, r in sect if label == 6]
            (m,) = [r for label, r in sect if label == 5]
            assert dot(a, b) == v and dot(a, m) == dot(b, m) == u
        else:
            assert k == 5 and word == (3,) * 5
            normals = [r for _, r in sect]
            x, y, z = map(sum, zip(*normals))
            assert x == y == 0 and REAL.gt(z, 0)
            assert all(r[2] == u for r in normals)
            for q in rays.values():
                a, b = [vector(fs[s.halfedges[e][0]].normal) for e in ((p, q), (q, p))]
                assert dot(a, b) == v
    assert stars == ({(3, 3, 4, 4): 3} if k == 4 else {(3, 3, 5, 5): 5, (5, 6, 6): 5, (3,) * 5: 1})


def reduced_caps(n, k, reverse=False):
    words = menu(n)
    pending = [start(k, b) for b in cap_bracelets(n // 4)]
    found = {}
    while pending:
        facets = pending.pop()
        # Skip the temporary section, which is not part of the angular base.
        if doubled_six(facets[1:]):
            continue
        try:
            s = Surface(facets)
        except Invalid:
            continue
        if not s.starts:
            assert len(s.rays) - len(s.halfedges) // 2 + len(facets) == 2
            cap = [(f.ring, f.word) for f in facets[1:]]
            full = cut_antiprism(cap, facets[0].ring)
            code = polygons_code(full)
            t = CoreTopology(code)
            if not wheels(t) and suppress(code) == code:
                found[code] = potential(t, code)
                if found[code]:
                    certify_base(s, cap, full, k)
            continue
        # Every finite endpoint gives a complete list of possible neighbours.
        edges = reversed(s.starts) if reverse else s.starts
        best = None
        for edge in edges:
            choices = cap_options(s, edge, words)
            if choices is not None and (best is None or len(choices) < len(best[1])):
                best = edge, choices
                if not choices:
                    break
        if best is None:
            raise RuntimeError("Unresolved angular rim without a finite edge")
        edge, choices = best
        pending.extend(s.advance(edge, x) for x in choices)
    return found


def short_search():
    """Return reduced maps, potential large caps and the continuous-fold audit."""
    with ctx.workprec(224):
        audit = check_all()
    eight = reduced()
    big = {}
    with ctx.workprec(192):
        for n, k in [(12, 4), (16, 4), (20, 4), (20, 5)]:
            caps = reduced_caps(n, k)
            assert caps == reduced_caps(n, k, reverse=True)
            big.update(caps)
    return eight, big, audit
