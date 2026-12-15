"""Pass B. Local links, layers and growth of partial convex surfaces.

For a free edge the other panel traverses it backwards. If one endpoint
imposes a finite fold list, enumerate all panel words in the residual
alphabet at every such fold. Otherwise defer this edge. A nonempty
boundary without a finite pivot requires a separate completion argument.
"""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from math import gcd
from typing import NamedTuple

from flint import arb, ctx, fmpq
from flint.types._gr import gr_complex_qqbar_ctx, gr_real_arb_ctx, gr_real_qqbar_ctx


# Algebraic numbers and interval enclosures
@cache
def trig_ball(n):
    r = fmpq(n - 2, n)
    return arb.cos_pi_fmpq(r), arb.sin_pi_fmpq(r)


# The residual alphabet
T, A, Z, B = (3,) * 3, (3, 6, 3, 6), (3, 3, 6, 6), (3, 6, 6, 6, 6)


def rotations(w):
    return {w[i:] + w[:i] for i in range(len(w))}


def menu(n):
    constant = {(k,) * k for k in (3, 4, 5, 6, 8, 10, 12, 16, 20) if k <= n}
    return sorted(constant | rotations(A) | rotations(Z) | rotations(B))


def relabel(cycle, offset, direction):
    return tuple(cycle[(offset + direction * i) % len(cycle)] for i in range(len(cycle)))


# Linear bounds on quadrivalent folds
def quad_constraints(face, state, trig):
    # Spherical quadrilateral O-P-R-Q has sides A=OP (marked), B=OQ,
    # C=PR, D=QR. The edge dihedral is the angle at O. If z=cos(O),
    # then x=cos(PQ)=base+scale*z. The open inequalities below mean
    # -1<z<1, both triangles nondegenerate, and the angles at P,Q < pi.
    ca, sa = trig(face)
    cb, sb = trig(state[0])
    cc, sc = trig(state[-1])
    cd, sd = trig(state[1])
    base, scale = ca * cb, sa * sb
    p_slope, q_slope = ca * sc + cc * sa, cb * sd + cd * sb
    return [
        (1, 1),
        (1, -1),
        (base - cc * cd + sc * sd, scale),
        (cc * cd + sc * sd - base, -scale),
        (cb * sc + cd * sa - p_slope * base, -p_slope * scale),
        (ca * sd + cc * sb - q_slope * base, -q_slope * scale),
    ]


# The topology of a first layer
def layer_patch(seed, edge_words, corner_words):
    """Name all forced common edges, leaving the outer boundary free."""
    n = len(seed)
    if n < 3 or not len(edge_words) == len(corner_words) == n:
        raise ValueError("Expected one edge word and one corner slot per seed vertex.")
    base = [f"base_{i}" for i in range(n)]
    incoming = [f"spoke_{i}" for i in range(n)]
    outgoing = [f"out_{i}" if word else incoming[i] for i, word in enumerate(corner_words)]
    faces = [list(zip(base, seed))]
    for i, word in enumerate(edge_words):
        if len(word) < 3:
            raise ValueError("An edge panel needs at least three sides.")
        outer = [f"rim_{i}_{j}" for j in range(len(word) - 3)]
        edges = [base[i], incoming[(i + 1) % n], *outer, outgoing[i]]
        faces.append(list(zip(edges, word)))
    for i, word in enumerate(corner_words):
        if word:
            if len(word) < 3:
                raise ValueError("A corner-only panel needs at least three sides.")
            outer = [f"corner_{i}_{j}" for j in range(len(word) - 2)]
            edges = [incoming[i], *outer, outgoing[i]]
            faces.append(list(zip(edges, word)))
    return faces


def flip_panel(word):
    # Reversing the marked edge exchanges its ends and reverses the far chain.
    return (word[1], word[0], *word[:1:-1])


class Partition:
    def __init__(self, n):
        self.p = list(range(n))

    def root(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a

    def join(self, a, b):
        a, b = self.root(a), self.root(b)
        if a == b:
            return False
        self.p[max(a, b)] = min(a, b)
        return True


FACE = (3, 6, 6, 6, 6)


# Projecting a link onto two neighboring folds
def sin_from_cos(x):
    # The actual cosine is in [-1,1], even if its interval extends past an endpoint.
    radicand = 1 - x * x
    if radicand > 0:
        return radicand.sqrt()
    return arb(0).union(radicand.upper().max(0).sqrt())


@cache
def real_ball_field(precision):
    return gr_real_arb_ctx.new(precision)


def ball(x):
    return arb(repr(real_ball_field(ctx.prec)(x)))


def spokes(f, state, x, y):
    """Cosines at the left and right off-base spokes of a marked corner."""
    cf, sf = trig_ball(f)
    cl, sl = trig_ball(state[0])
    cr, sr = trig_ball(state[-1])
    if len(state) == 2:
        cosine = (cf - cl * cr) / (sl * sr)
        return cosine, cosine
    cm, sm = trig_ball(state[1])
    return (
        (cf * cr + sf * sr * y - cl * cm) / (sl * sm),
        (cf * cl + sf * sl * x - cr * cm) / (sr * sm),
    )


# Exact transfer across a corner
REAL = gr_real_qqbar_ctx.new()
COMPLEX = gr_complex_qqbar_ctx.new()


class Undecided(Exception):
    """Arb cannot decide the sign at the working precision."""


@cache
def trig(n, exact):
    if not exact:
        return trig_ball(n)
    # Principal rational power exp(2*pi*i/n) at a primitive root of unity.
    root = COMPLEX(-1) ** (COMPLEX(2) / n)
    return -REAL(root.real), REAL(root.imag)


def positive(value, exact):
    if exact:
        return REAL.gt(value, 0)
    if value > 0:
        return True
    if value <= 0:
        return False
    raise Undecided


@cache
def tri_cos(f, adjacent, opposite, exact):
    cf, sf = trig(f, exact)
    ca, sa = trig(adjacent, exact)
    co, _ = trig(opposite, exact)
    return (co - cf * ca) / (sf * sa)


def quad_step(f, state, incoming, exact):
    """Return outgoing (cos,sin), or None for an improper spherical link.

    Let u,v be the unit rays of F at angle f, and let w,z make angles
    a with u and c with v, respectively; the required angle wz is b.
    Orient u,v to give normal k and use tangent direction v->u at v.
    The unit vector w has components (t,ell,h) in the basis
    (v,tangent,k). The unknown z has components (cos c,sin c*X,sin c*Y).
    Dot(w,z)=cos b gives ell*X+h*Y=p with X^2+Y^2=1. Strict convexity
    selects the solution with ell*Y-h*X>0. Of the other directed 3x3
    determinants, det(w,u,v)>0 follows from the incoming fold, det(u,v,z)
    has the sign of Y, and det(z,w,u) has the sign of the last expression.
    Thus the four rays form a strict convex quadrilateral in a hemisphere.
    """
    a, b, c = state
    cf, sf = trig(f, exact)
    ca, sa = trig(a, exact)
    cb, _ = trig(b, exact)
    cc, sc = trig(c, exact)
    x, y = incoming
    t = ca * cf + sa * x * sf
    ell = (ca - t * cf) / sf
    h = sa * y
    p = (cb - t * cc) / sc
    norm = ell * ell + h * h
    discriminant = norm - p * p
    if not positive(discriminant, exact):
        return None
    g = discriminant.sqrt()
    out_x = (ell * p - h * g) / norm
    out_y = (h * p + ell * g) / norm
    if not positive(out_y, exact):
        return None
    last_det = (cc * sf - sc * out_x * cf) * y - sc * out_y * x
    if not positive(last_det, exact):
        return None
    return out_x, out_y


@cache
def fold_steps(f, anchor, steps, exact):
    if not steps:
        left, right = anchor
        x = tri_cos(f, right, left, exact)
        return x, (1 - x * x).sqrt()
    incoming = fold_steps(f, anchor, steps[:-1], exact)
    if incoming is None:
        return None
    label, state = steps[-1]
    return quad_step(label, state, incoming, exact)


class FaceCatalogue:
    def __init__(self, n):
        self.entries = tuple(menu(n))

    @cache
    def edge_words(self, a, b):
        return tuple(w for w in self.entries if w[:2] == (a, b))

    @cache
    def corner_words(self, a):
        return tuple(w for w in self.entries if w[0] == a)

    def admits_edge(self, a, b):
        return bool(self.edge_words(a, b))


CATALOGUE = FaceCatalogue(20)
OCTAGON = FaceCatalogue(8)


def move_pattern(pattern, offset, direction):
    moved = relabel(pattern, offset, direction)
    return moved if direction == 1 else tuple(state[::-1] for state in moved)


# The trivalent cosine formula
def c(k):
    return trig(k, True)[0]


def s(k):
    return trig(k, True)[1]


def fold_cosine(k, a, b):
    return (c(b) - c(a) * c(k)) / (s(k) * s(a))


def sine(cosine):
    return (1 - cosine * cosine).sqrt()


def transfer(label, state, cosine):
    """Cosine at the other endpoint of the marked sector, for a strict link."""
    result = quad_step(label, state, (cosine, sine(cosine)), True)
    assert result is not None
    return result[0]


@cache
def quad_domain(label, state):
    """Exact endpoints of the open interval for the incoming fold cosine."""
    low, high = REAL(-1), REAL(1)
    for intercept, slope in quad_constraints(label, state, lambda n: trig(n, True)):
        if REAL.gt(slope, 0):
            value = -intercept / slope
            if REAL.gt(value, low):
                low = value
        elif REAL.lt(slope, 0):
            value = -intercept / slope
            if REAL.lt(value, high):
                high = value
        else:
            assert REAL.gt(intercept, 0)
    assert REAL.lt(low, high)
    return low, high


def boundary_transfer(label, state, x):
    """Continuous extension of the convex four-link transfer to its endpoints."""
    low, high = quad_domain(label, state)
    if x == low:
        return quad_domain(label, state[::-1])[1]
    if x == high:
        return quad_domain(label, state[::-1])[0]
    assert REAL.lt(low, x) and REAL.lt(x, high)
    return transfer(label, state, x)


# Angular consistency around a marked face
@cache
def _fold(key, exact):
    if exact:
        seed, star, path = key
        reduced = []
        for label, state in path:
            if reduced and reduced[-1] == (label, state[::-1]):
                reduced.pop()
            else:
                reduced.append((label, state))
        if len(reduced) < len(path):
            # Reversing a strict spherical link inverts its fold transfer.
            # First certify every strict inequality on the unreduced path,
            # so cancellation cannot hide a fold outside its open domain.
            with ctx.workprec(192):
                try:
                    certified = fold_steps(*key, False)
                except Undecided:
                    certified = fold_steps(*key, True)
            if certified is None:
                raise ValueError("Seed dihedral exits the strict convex link interval")
            return _fold((seed, star, tuple(reduced)), True)
    try:
        value = fold_steps(*key, exact)
    except Undecided:
        value = fold_steps(*key, True)
        if value is not None:
            return ball(value[0])
    if value is None:
        raise ValueError("Seed dihedral exits the strict convex link interval")
    return value[0]


@cache
def _quad_spokes(f, state, incoming_key, outgoing_key, exact):
    incoming = _fold(incoming_key, exact)
    outgoing = _fold(outgoing_key, exact)
    cf, sf = trig(f, exact)
    ca, sa = trig(state[0], exact)
    cb, sb = trig(state[1], exact)
    cc, sc = trig(state[2], exact)
    # The two diagonals in the spherical link f,a,b,c are seen both from
    # the seed sector and from the opposite corner.
    return (
        (cf * cc + sf * sc * outgoing - ca * cb) / (sa * sb),
        (cf * ca + sf * sa * incoming - cc * cb) / (sc * sb),
    )


def layer_word_domains(belt, catalogue):
    """Whole-face choices on the edges and at the quadrivalent corners."""
    edges = tuple(catalogue.edge_words(s[-1], belt[(i + 1) % len(belt)][0]) for i, s in enumerate(belt))
    corners = tuple(catalogue.corner_words(s[1]) if len(s) == 3 else ((),) for s in belt)
    return edges, corners


def layer_spokes(face, belt, exact=True):
    n = len(face)
    if n != len(belt) or any(len(s) not in (2, 3) for s in belt):
        raise ValueError("Expected one three- or four-valent star per seed vertex")
    anchors = [i for i, state in enumerate(belt) if len(state) == 2]
    if not anchors:
        raise ValueError("The seed requires at least one trivalent anchor")

    # Propagate from both anchors to a common midpoint. Taking the long way
    # through a pair of inverse quadrilateral transfers can needlessly
    # introduce and then eliminate a high-degree algebraic extension.
    edge_keys = [None] * n
    for left, right in zip(anchors, anchors[1:] + [anchors[0] + n]):
        middle = (left + right - 1) // 2
        for anchor, step, first_edge in ((left, 1, left), (right, -1, right - 1)):
            seed = face[anchor % n]
            star = tuple(belt[anchor % n])[::step]
            path = ()
            for e in range(first_edge, middle + step, step):
                if e != first_edge:
                    i = (e if step == 1 else e + 1) % n
                    path += ((face[i], tuple(belt[i])[::step]),)
                key = seed, star, path
                fold = _fold(key, exact)
                prior = edge_keys[e % n]
                if prior is not None:
                    other = _fold(prior, exact)
                    if fold != other if exact else not fold.overlaps(other):
                        raise ValueError("Trivalent anchors give inconsistent seed dihedrals")
                if prior is None or (len(path), key) < (len(prior[2]), prior):
                    edge_keys[e % n] = key
    spokes = []
    for i, state in enumerate(map(tuple, belt)):
        if len(state) == 2:
            spoke = tri_cos(*state, face[i], exact)
            spokes.append((spoke, spoke))
        else:
            args = (face[i], state, edge_keys[i - 1], edge_keys[i])
            reverse = (face[i], state[::-1], edge_keys[i], edge_keys[i - 1])
            spokes.append(
                _quad_spokes(*args, exact) if args <= reverse else _quad_spokes(*reverse, exact)[::-1]
            )
    return tuple(spokes)


# Ray reconstruction and gap tests
@cache
def angle(n):
    return Fraction(n - 2, n)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def convex(rays):
    # All other unit rays must lie strictly on one side of every edge plane.
    n = len(rays)
    if n < 3:
        return False
    for i in range(n):
        normal = cross(rays[i], rays[(i + 1) % n])
        if any(not REAL.gt(dot(normal, rays[(i + k) % n]), 0) for k in range(2, n)):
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


def decode_fold(i):
    """Exact cosine represented by a fold identifier."""
    return _fold_values[i]


@cache
def sin_fold(i):
    x = _fold_values[i]
    return (1 - x * x).sqrt()


def known_rays(labels, ids):
    zero = REAL(0)
    c, s = trig(labels[0], True)
    rays = [(REAL(1), zero, zero), (c, s, zero)]
    for j, i in enumerate(ids, 1):
        previous, u = rays[-2:]
        v = tuple((z - c * y) / s for z, y in zip(previous, u))
        normal = tuple(y / s for y in cross(previous, u))
        c, s = trig(labels[j], True)
        x, y = _fold_values[i], sin_fold(i)
        rays.append(tuple(c * p + s * (x * q + y * r) for p, q, r in zip(u, v, normal)))
    return rays


def gap_label(cosine, budget):
    """Return the exact face label spanning a given gap, including labels >60."""
    # The cosine is strictly inside (-1,1), so some precision separates the
    # inverse image from the singularities and leaves at most one integer.
    precision = 96
    while True:
        with ctx.workprec(precision):
            pi = arb.pi()
            index = 2 * pi / (pi - ball(cosine).acos())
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
    denom = 1 - g * g
    coeff_u, coeff_v = (p - g * q) / denom, (q - g * p) / denom
    mid = tuple(coeff_u * ui + coeff_v * vi for ui, vi in zip(u, v))
    height_sq = (1 - dot(mid, mid)) / denom
    if REAL.gt(height_sq, 0):
        height = height_sq.sqrt()
        return tuple(m + height * n for m, n in zip(mid, cross(u, v)))
    return None


def outer_link(labels, folds):
    """Can these fixed incident sectors occur consecutively in a convex link?"""
    labels = tuple(labels)
    if len(folds) != len(labels) - 1 or not labels:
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
    budget = 2 - used
    if gap_label(g, budget) is not None:
        return True
    # The budget is <=pi. Two missing sectors are then both strictly
    # smaller than 120 degrees. Three would consume the entire budget.
    for first, last in product((3, 4, 5), repeat=2):
        if angle(first) + angle(last) >= budget:
            continue
        w = extra_rays(rays, g, first, last)
        if w is not None and convex([*rays, w]):
            return True
    return False


def _interval_convex(rays):
    n = len(rays)
    strict = True
    for i in range(n):
        normal = cross(rays[i], rays[(i + 1) % n])
        for k in range(2, n):
            determinant = dot(normal, rays[(i + k) % n])
            if determinant < 0:
                return False
            if not determinant > 0:
                strict = False
    return True if strict else None


def interval_outer_link(labels, arb_folds):
    """Outward intervals decide strict tests; None requests exact arithmetic."""

    used = sum(map(angle, labels))
    if used >= 2:
        return False
    if used < 1 or len(labels) == 1:
        return True
    if len(arb_folds) != len(labels) - 1:
        raise ValueError("one fold per internal ray required")
    c, s = trig_ball(labels[0])
    rays = [(arb(1), arb(0), arb(0)), (c, s, arb(0))]
    for j, x in enumerate(arb_folds, 1):
        previous, u = rays[-2:]
        v = tuple((z - c * y) / s for z, y in zip(previous, u))
        normal = tuple(y / s for y in cross(previous, u))
        c, s = trig_ball(labels[j])
        y = sin_from_cos(x)
        rays.append(tuple(c * p + s * (x * q + y * r) for p, q, r in zip(u, v, normal)))
    if _interval_convex(rays) is False:
        return False
    g = dot(rays[0], rays[-1])
    if not (-1 < g and g < 1):
        return None
    budget = 2 - used
    pi = arb.pi()
    index = 2 * pi / (pi - g.acos())
    uncertain = not index.is_finite()
    if index.is_finite() and index.contains_integer():
        candidate = index.unique_fmpz()
        uncertain = candidate is None or (int(candidate) >= 3 and angle(int(candidate)) < budget)
    denom = 1 - g * g
    u, v = rays[0], rays[-1]
    for first, last in product((3, 4, 5), repeat=2):
        if angle(first) + angle(last) >= budget:
            continue
        p, q = trig_ball(last)[0], trig_ball(first)[0]
        coeff_u, coeff_v = (p - g * q) / denom, (q - g * p) / denom
        mid = tuple(coeff_u * ui + coeff_v * vi for ui, vi in zip(u, v))
        height_sq = (1 - dot(mid, mid)) / denom
        if height_sq < 0:
            continue
        if not height_sq > 0:
            uncertain = True
            continue
        height = height_sq.sqrt()
        w = tuple(m + height * n for m, n in zip(mid, cross(u, v)))
        valid = _interval_convex([*rays, w])
        if valid is True:
            return True
        if valid is None:
            uncertain = True
    return None if uncertain else False


# Root symmetry and first-layer enumeration
def belt_symmetries(face, belt):
    """Return the rotations and reflections preserving both the face and the stars."""
    face = tuple(face)
    belt = tuple(map(tuple, belt))
    if len(face) < 3 or len(face) != len(belt):
        raise ValueError("expected one belt star at each vertex of a polygon")
    return tuple(
        (k, d)
        for d in (1, -1)
        for k in range(len(face))
        if relabel(face, k, d) == face and move_pattern(belt, k, d) == belt
    )


def orbit(assignment, symmetries):
    panels, corners = assignment
    result = set()
    for k, d in symmetries:
        if d == 1:
            result.add((relabel(panels, k, d), relabel(corners, k, d)))
        else:
            edges = tuple(flip_panel(panels[(k - i - 1) % len(panels)]) for i in range(len(panels)))
            vertices = tuple(w[:1] + w[:0:-1] for w in relabel(corners, k, d))
            result.add((edges, vertices))
    return result


def linked_assignments(belt, edges, corners, spokes, check_link):
    """Generate indexed face words compatible at the outer ends of the spokes.

    The inputs are the rooted domains and folds returned by layer_cycle or
    layer_cycle_balls, possibly filtered by face type. check_link(labels, folds)
    tests each open chain of incident sectors. A pyramid of three to five
    triangles is passed through for the separate closed-apex test in outer_ring_ok.
    """
    if not (len(belt) == len(edges) == len(corners) == len(spokes)):
        raise ValueError("expected edge and corner domains and a pair of folds per vertex")
    if any(not domain for domain in corners):
        return
    # Store the cosine of the spoke immediately preceding each panel.
    slots, domains, folds = [], [], []
    for i, state in enumerate(belt):
        if len(state) == 3:
            slots.append(("corner", i))
            domains.append(corners[i])
            folds.append(spokes[i][0])
        slots.append(("edge", i))
        domains.append(edges[i])
        folds.append(spokes[i][1])

    size = len(slots)
    # An edge-face triangle identifies the outer ends of its two spokes.
    # A corner-only triangle has a genuine edge between those ends.
    triangle = (3, 3, 3)
    choices = []
    for (kind, _), domain in zip(slots, domains):
        if not domain:
            return
        if kind == "edge" and triangle in domain:
            others = tuple(w for w in domain if w != triangle)
            # None marks coincident spoke ends. Only add a second branch when
            # there is an actual nontriangular panel available at this edge.
            choices.append((None, others) if others else (None,))
        else:
            choices.append((domain,))

    checked = {}

    def joins(i, j, a, b):
        key = i, j, a, b
        if key not in checked:
            steps = (j - i) % size or size
            labels = (a,) + (3,) * (steps - 1) + (b,)
            cosines = tuple(folds[(i + t) % size] for t in range(1, steps + 1))
            checked[key] = check_link(labels, cosines)
        return checked[key]

    def before(i, w):
        return w[-1] if slots[i][0] == "edge" else w[1]

    def after(i, w):
        return w[2] if slots[i][0] == "edge" else w[-1]

    for branch in product(*choices):
        active = [i for i, domain in enumerate(branch) if domain is not None]
        if not active:
            # All panels meet at one vertex. Six equilateral triangles already
            # consume its entire angle budget.
            if size < 6:
                yield (triangle,) * size, ((),) * size
            continue
        transitions = {}
        for i, j in zip(active, active[1:] + active[:1]):
            left = {after(i, w) for w in branch[i]}
            right = {before(j, w) for w in branch[j]}
            pairs = {(a, b) for a, b in product(left, right) if joins(i, j, a, b)}
            if not pairs:
                break
            transitions[i, j] = pairs
        else:
            pivot = min(range(len(active)), key=lambda k: len(branch[active[k]]))
            order = active[pivot:] + active[:pivot]
            path = [triangle] * size

            def walk(depth):
                if depth == len(order):
                    i, j = order[-1], order[0]
                    if (after(i, path[i]), before(j, path[j])) in transitions[i, j]:
                        panel_words, corner_words = [()] * len(belt), [()] * len(belt)
                        for (kind, index), word in zip(slots, path):
                            (panel_words if kind == "edge" else corner_words)[index] = word
                        yield tuple(panel_words), tuple(corner_words)
                    return
                j = order[depth]
                i = order[depth - 1]
                for word in branch[j]:
                    if depth and (after(i, path[i]), before(j, word)) not in transitions[i, j]:
                        continue
                    path[j] = word
                    yield from walk(depth + 1)

            yield from walk(0)


# Closed walks and a Burnside check
def oriented_stars(n, labels):
    # A link has perimeter < 2pi and each side is shorter than its complement.
    # Four or more external sectors consume at least 240 degrees before the seed.
    rows = set()
    for size in range(2, 5):
        for fan in combinations_with_replacement(labels, size):
            perimeter = angle(n) + sum(map(angle, fan))
            if 2 * angle(n) < perimeter < 2:
                rows.update(permutations(fan))
    return sorted(rows)


def dihedral_counts(graph, n):
    """Burnside count for an even ring. Reflection also reverses each fan."""
    assert n % 2 == 0
    assert all(a[::-1] in graph[b[::-1]] for a in graph for b in graph[a])

    @cache
    def walks(a, b, length):
        if length == 0:
            return int(a == b)
        return sum(walks(t, b, length - 1) for t in graph[a])

    rotations = [sum(walks(a, a, gcd(n, i)) for a in graph) for i in range(n)]
    fixed = [a for a in graph if a == a[::-1]]
    vertices = sum(walks(a, b, n // 2) for a in fixed for b in fixed)
    edges = sum(
        walks(a, b, n // 2 - 1)
        for a in graph
        if a in graph[a[::-1]]
        for b in graph
        if b[::-1] in graph[b]
    )
    numerator = sum(rotations) + (n // 2) * (vertices + edges)
    assert numerator % (2 * n) == 0
    return dict(
        labelled=rotations[0],
        rotations=rotations,
        vertex_reflection=vertices,
        edge_reflection=edges,
        up_to_dihedral=numerator // (2 * n),
    )


def closed_rings(graph, n):
    def extend(path):
        if len(path) == n:
            if path[0] in graph[path[-1]]:
                yield path
            return
        for fan in graph[path[-1]]:
            yield from extend(path + (fan,))

    return [r for a in graph for r in extend((a,))]


def representatives(rings):
    return sorted(
        {min(move_pattern(r, i, sign) for i in range(len(r)) for sign in (1, -1)) for r in rings}
    )


@dataclass(frozen=True)
class RimVertex:
    labels: tuple
    folds: tuple  # interned algebraic cosines


def link_fold(rays, labels, i):
    c, s = trig(labels[i - 1], True)
    d, t = trig(labels[i], True)
    return fold_id((dot(rays[i - 1], rays[(i + 1) % len(rays)]) - c * d) / (s * t))


@cache
def vector(key):
    """Recover a FLINT unit vector from its three exact scalar identifiers."""
    return tuple(map(decode_fold, key))


@cache
def _enlarged_link(fan, label, fold, start):
    labels = fan.labels + (label,) if start else (label,) + fan.labels
    folds = fan.folds + (fold,) if start else (fold,) + fan.folds
    return outer_link(labels, tuple(map(decode_fold, folds)))


def neg(a):
    return tuple(-x for x in a)


def combination(a, u, b, v):
    return tuple(a * x + b * y for x, y in zip(u, v))


def unit(v):
    length = dot(v, v).sqrt()
    return tuple(x / length for x in v)


def vector_id(v):
    """An exact, hashable key using algebraic scalar interning."""
    return tuple(fold_id(x) for x in v)


def edge_directions(frame, word):
    """Rotate the first edge through the exterior angles in positive order."""
    normal, first = frame
    directions = [first]
    for label in word[1:] + word[:1]:
        c, s = trig(label, True)
        d = directions[-1]
        directions.append(combination(-c, d, s, cross(normal, d)))
    assert directions.pop() == first
    return tuple(directions)


def neighbor_normal(n, d, cosine):
    # d follows the rim in the direction of the exterior face,
    # opposite to the octagon's positively oriented boundary edge.
    return combination(-cosine, n, (1 - cosine * cosine).sqrt(), cross(n, d))


@cache
def restricted_gap(labels, ids, allowed):
    """Check the gap in an outer spoke link using the residual face alphabet."""
    # Called after the unrestricted exact link test has accepted the chain.
    used = sum(map(angle, labels))
    if used < 1:
        # Two sectors of combined angle < pi may be completed by a reversed
        # copy of the same two sectors; their labels are already allowed.
        return True
    rays = known_rays(labels, ids)
    gap = dot(rays[0], rays[-1])
    if gap == 1:
        return True  # The preceding check certified a closed convex link.
    budget = 2 - used
    if gap_label(gap, budget) in allowed:
        return True
    # For budget <= pi two missing sectors must both have label at most 5.
    for a, b in product(allowed & {3, 4, 5}, repeat=2):
        if angle(a) + angle(b) < budget:
            ray = extra_rays(rays, gap, a, b)
            if ray is not None and convex([*rays, ray]):
                return True
    return False


# Consistent edge pairings on a partial surface
class Facet(NamedTuple):
    ring: tuple
    word: tuple
    normal: tuple
    directions: tuple


@cache
def opposite(direction):
    return vector_id(neg(vector(direction)))


@cache
def fold(left, right):
    return fold_id(-dot(vector(left), vector(right)))


@cache
def _vector_balls(key):
    return tuple(map(ball, vector(key)))


@cache
def support_sign(normal, direction):
    enclosed = dot(_vector_balls(normal), _vector_balls(direction))
    if enclosed > 0:
        return 1
    if enclosed < 0:
        return -1
    return REAL.cmp(dot(vector(normal), vector(direction)), 0)


@cache
def fan(labels, normals):
    return RimVertex(labels, tuple(fold(a, b) for a, b in zip(normals, normals[1:])))


@cache
def angle_sum(labels):
    return sum(map(angle, labels))


def encode(facets):
    return tuple(
        Facet(tuple(r), tuple(w), vector_id(n), tuple(map(vector_id, ds))) for r, w, n, ds in facets
    )


class Invalid(Exception):
    """A necessary condition for a convex face-to-face completion failed."""


def rotation(facet, word, directions):
    """Locate the proposed traversal on a facet with the same outward normal."""
    if directions[0] not in facet.directions or len(word) != len(facet.word):
        return None
    k = facet.directions.index(directions[0])
    if facet.word[k:] + facet.word[:k] != word:
        return None
    if facet.directions[k:] + facet.directions[:k] != directions:
        return None
    return k


class Surface:
    def __init__(self, facets):
        self.facets = facets
        self.by_normal = {f.normal: f for f in facets}
        assert len(self.by_normal) == len(facets)
        self.rays = defaultdict(dict)
        self.halfedges = {}
        sectors = defaultdict(dict)
        for i, face in enumerate(facets):
            ring = face.ring
            if len(ring) != len(set(ring)):
                raise Invalid("repeated facet vertex")
            for k, (a, b, d) in enumerate(zip(ring, ring[1:] + ring[:1], face.directions, strict=True)):
                if (a, b) in self.halfedges:
                    raise Invalid("duplicate directed edge")
                if (b, a) in self.halfedges and self.halfedges[b, a][1] != opposite(d):
                    raise Invalid("inconsistent shared-edge direction")
                self.halfedges[a, b] = (i, d)
                # At this stage all coincident rays must already have been glued.
                old_b = self.rays[a].setdefault(d, b)
                old_a = self.rays[b].setdefault(opposite(d), a)
                assert (old_a, old_b) == (a, b)
                sectors[a][ring[k - 1]] = (b, face.word[k], face.normal)

        self.starts, self.ends = {}, {}
        for vertex, edges in sectors.items():
            if angle_sum(tuple(sorted(label for _, label, _ in edges.values()))) >= 2:
                raise Invalid("vertex angle budget")
            # Only the two boundary rays of this maximal facet can be tangent.
            for prev, (nxt, _, normal) in edges.items():
                for direction, neighbor in self.rays[vertex].items():
                    if neighbor not in (prev, nxt) and support_sign(normal, direction) >= 0:
                        raise Invalid("vertex supporting plane")

            starts = edges.keys() - {nxt for nxt, _, _ in edges.values()}
            used = set()
            for initial in sorted(starts):
                p = initial
                labels, normals = [], []
                while p in edges:
                    used.add(p)
                    p, label, normal = edges[p]
                    labels.append(label)
                    normals.append(normal)
                chain = fan(tuple(labels), tuple(normals))
                self.ends[initial, vertex] = chain
                self.starts[vertex, p] = chain
            if starts and len(used) != len(edges):
                raise Invalid("closed link alongside a second fan")
            if not starts:
                p = next(iter(edges))
                while p not in used:
                    used.add(p)
                    p = edges[p][0]
                if len(used) != len(edges):
                    raise Invalid("disconnected closed link")
        assert self.starts.keys() == self.ends.keys()

    def advance(self, edge, choice):
        a, b = edge
        normal, word, directions = choice
        facets = self.facets
        prior = self.by_normal.get(normal)
        new_rays = defaultdict(dict)
        if prior is None:
            start = max(self.rays) + 1
            ring = (b, a, *range(start, start + len(word) - 2))
            facets += (Facet(ring, word, normal, directions),)
            joins = []
            for j, (v, d) in enumerate(zip(ring, directions)):
                z = ring[(j + 1) % len(ring)]
                for x, y, direction in ((v, z, d), (z, v, opposite(d))):
                    other = self.rays.get(x, {}).get(direction)
                    if other is not None and other != y:
                        joins.append((y, other))
                    new_rays[x][direction] = y
        else:
            k = rotation(prior, word, directions)
            assert k is not None
            joins = [(b, prior.ring[k]), (a, prior.ring[(k + 1) % len(word)])]
            assert any(x != y for x, y in joins)
        if not joins:
            return facets

        # Merging two vertices can force their neighbors to merge as well.
        parents = {}
        rays = {}

        def root(v):
            while v in parents:
                v = parents[v]
            return v

        def outgoing(v):
            if v not in rays:
                rays[v] = self.rays.get(v, {}).copy()
                rays[v].update(new_rays.get(v, {}))
            return rays[v]

        while joins:
            x, y = map(root, joins.pop())
            if x == y:
                continue
            if x > y:
                x, y = y, x
            keep, other = outgoing(x), outgoing(y)
            parents[y] = x
            for direction, z in other.items():
                if direction in keep:
                    joins.append((keep[direction], z))
                else:
                    keep[direction] = z
        return tuple(
            f if parents.keys().isdisjoint(f.ring) else f._replace(ring=tuple(map(root, f.ring)))
            for f in facets
        )


# Forced identifications on the rim
# A panel recurs across many assignments. Intern exact vectors,
# not rounded coordinates. This bounds allocation per distinct frame.
@cache
def _panel_directions(normal, first, word):
    return edge_directions((vector(normal), vector(first)), word)


@cache
def _reversed_direction(v):
    return neg(vector(v))


def oriented_disk(model, frames, *, join_coincident_rays):
    """Return distinct facets as (vertex ring, angle word, normal, directions).

    A facet with a given outward normal is unique in a convex polyhedron.
    For the supplied disk the intrinsic seam identifications already equate
    all copies. Equal directed rays at the same vertex must also represent
    the same complete edge of the polyhedron. Joining these edges removes
    spurs from the exposed boundary when a star is already full.
    """
    entries, _ = model
    by_normal, occurrences, facets = {}, defaultdict(list), []
    nvertices = 0
    for face, frame in zip(entries, frames, strict=True):
        edges, word = zip(*face)
        dirs = _panel_directions(*map(vector_id, frame), word)
        normal = vector_id(frame[0])
        start = edges.index(min(edges))
        ordered = tuple((edges[j], word[j], vector_id(dirs[j])) for j in range(len(edges)))
        signature = ordered[start:] + ordered[:start]
        if normal in by_normal:
            if by_normal[normal] != signature:
                raise ValueError("Coincident supporting facets require further identifications")
            continue
        by_normal[normal] = signature
        ring = tuple(range(nvertices, nvertices + len(face)))
        nvertices += len(face)
        facets.append((ring, word, frame[0], dirs))
        for j, e in enumerate(edges):
            occurrences[e].append((ring[j], ring[(j + 1) % len(ring)], dirs[j]))
    vertices = Partition(nvertices)
    for sides in occurrences.values():
        assert len(sides) in (1, 2)
        if len(sides) == 2:
            (a, b, d), (c, e, f) = sides
            assert d == _reversed_direction(vector_id(f))
            vertices.join(a, e)
            vertices.join(b, c)
    if join_coincident_rays:
        while True:
            rays = {}
            changed = False
            for ring, _, _, dirs in facets:
                for a, b, d in zip(ring, ring[1:] + ring[:1], dirs):
                    for v, w, r in ((a, b, d), (b, a, neg(d))):
                        key = vertices.root(v), vector_id(r)
                        other = rays.setdefault(key, w)
                        changed |= vertices.join(w, other)
            if not changed:
                break
    return [(tuple(vertices.root(v) for v in ring), word, n, ds) for ring, word, n, ds in facets]


class IncompatiblePanels(Exception):
    """A necessary supporting-facet condition for this whole layer fails."""


@cache
def _frames(belt, cosines, seed_word=FACE):
    n = len(seed_word)
    zero, one = REAL(0), REAL(1)
    seed = ((zero, zero, -one), (one, zero, zero))
    frames = [seed]
    incoming, outgoing = [None] * n, [None] * n
    for i, d in enumerate(edge_directions(seed, seed_word)):
        j = (i + 1) % n
        first = neg(d)
        normal = neighbor_normal(seed[0], first, decode_fold(cosines[i]))
        frames.append((normal, first))
        interior = cross(normal, first)
        ca, sa = trig(belt[i][-1], True)
        cb, sb = trig(belt[j][0], True)
        outgoing[i] = combination(-ca, first, sa, interior)
        incoming[j] = combination(cb, first, sb, interior)
    for i, state in enumerate(belt):
        a, b = incoming[i], outgoing[i]
        assert REAL.gt(a[2], 0) and REAL.gt(b[2], 0)
        if len(state) == 2:
            assert a == b, "The two trivalent spoke directions disagree"
        else:
            assert dot(a, b) == trig(state[1], True)[0], "The corner-only facet angle disagrees"
            frames.append((unit(cross(a, b)), a))
    # Distinct neighbors of the maximal seed facet meet it along different
    # edges or at a strict corner only. In a convex polyhedron one outward
    # unit normal exposes just one maximal facet.
    if len({vector_id(normal) for normal, first in frames}) != len(frames):
        raise IncompatiblePanels("Distinct seed neighbors require the same outward unit normal")
    return tuple(frames)


# All continuations from a finite endpoint
def strict_convex(rays):
    """A certified interval orientation may decide each strict determinant."""
    if len(rays) < 3:
        return False
    interval = _interval_convex([tuple(map(ball, ray)) for ray in rays])
    return convex(rays) if interval is None else interval


@cache
def finite(fan):
    """The finite link menu, with exact fallback for undecided orientations."""
    labels = fan.labels
    budget = 2 - sum(map(angle, labels))
    if budget > 1:
        return None
    if budget <= 0:
        return ()
    rays = known_rays(labels, fan.folds)
    gap = dot(rays[0], rays[-1])
    if gap == 1:
        if strict_convex(rays[:-1]):
            fold = link_fold(rays[:-1], labels, 0)
            return ((labels[-1], fold, labels[0], fold),)
        return ()
    if gap == -1 or not strict_convex(rays):
        return ()
    k, result = len(labels), set()

    def add(closed_rays, word):
        result.add(
            (word[-1], link_fold(closed_rays, word, 0), word[k], link_fold(closed_rays, word, k))
        )

    label = gap_label(gap, budget)
    if label is not None:
        add(rays, labels + (label,))
    for a, b in product((3, 4, 5), repeat=2):
        if angle(a) + angle(b) < budget:
            ray = extra_rays(rays, gap, a, b)
            if ray is not None and strict_convex([*rays, ray]):
                add([*rays, ray], labels + (a, b))
    return tuple(sorted(result))


@cache
def endpoint(fan, start):
    menu = finite(fan)
    if menu is None:
        return None
    return frozenset((b, y) if start else (a, x) for a, x, b, y in menu)


@cache
def angular_menu(start, end):
    """Return every rooted face word and fold permitted at both endpoints."""
    left, right = endpoint(start, True), endpoint(end, False)
    if left is None and right is None:
        return None
    if right is None:
        options = (
            (fold, w[-1:] + w[:-1]) for label, fold in left for w in CATALOGUE.corner_words(label)
        )
    else:
        options = ((fold, w) for label, fold in right for w in CATALOGUE.corner_words(label))
    result = []
    for fold, word in options:
        if left is None:
            if not _enlarged_link(start, word[1], fold, True):
                continue
        elif (word[1], fold) not in left:
            continue
        if right is None and not _enlarged_link(end, word[0], fold, False):
            continue
        result.append((fold, word))
    return tuple(sorted(result))


@cache
def turns(word):
    """Cosines and sines of accumulated exterior turns in a fixed face plane."""
    x, y = REAL(1), REAL(0)
    result = [(x, y)]
    for label in word[1:] + word[:1]:
        c, s = trig(label, True)
        x, y = -c * x - s * y, s * x - c * y
        result.append((x, y))
    assert result.pop() == result[0]
    return tuple(result)


@cache
def tangent_basis(old_normal, direction):
    n = vector(old_normal)
    first = neg(vector(direction))
    return n, first, cross(n, first)


@cache
def hinged_normal(old_normal, direction, fold):
    n, first, tangent = tangent_basis(old_normal, direction)
    return vector_id(combination(-decode_fold(fold), n, sin_fold(fold), tangent))


@cache
def hinged_directions(old_normal, direction, fold, word):
    n, first, tangent = tangent_basis(old_normal, direction)
    # With the first edge e as hinge, the new outward normal is -c*n+s*(n x e).
    # Therefore its cross product with e is -s*n-c*(n x e).
    side = combination(-sin_fold(fold), n, -decode_fold(fold), tangent)
    return tuple(vector_id(combination(x, first, y, side)) for x, y in turns(word))


def candidate(skin, edge, fold, word):
    face_index, direction = skin.halfedges[edge]
    old_normal = skin.facets[face_index].normal
    normal = hinged_normal(old_normal, direction, fold)
    prior = skin.by_normal.get(normal)
    if prior is None:
        return normal, word, hinged_directions(old_normal, direction, fold, word)
    first = vector_id(tangent_basis(old_normal, direction)[1])
    if first not in prior.directions or len(word) != len(prior.word):
        return None
    k = prior.directions.index(first)
    if prior.word[k:] + prior.word[:k] != word:
        return None
    # The oriented normal, first edge direction, and rooted word determine
    # all other directions uniquely by successive rotations in this plane.
    return normal, word, prior.directions[k:] + prior.directions[:k]


# Interval rejection with exact fallback
@cache
def _cos_ball(fold):
    return ball(decode_fold(fold))


def _single_labels(gap_cosine, budget):
    """Enclose the inverse image over all integer labels; None means unknown."""
    if gap_cosine > arb(1) / 2:
        return ()
    if -1 < gap_cosine and gap_cosine < 1:
        index = 2 * arb.pi() / (arb.pi() - gap_cosine.acos())
        if index.is_finite():
            if not index.contains_integer():
                return ()
            candidate = index.unique_fmpz()
            if candidate is not None:
                k = int(candidate)
                return (k,) if k >= 3 and angle(k) < budget else ()
    return None


def _hinge(left, right, a, b):
    ca, sa = trig_ball(a)
    cb, sb = trig_ball(b)
    return (dot(left, right) - ca * cb) / (sa * sb)


@cache
def _project(fan):
    """Each row gives incoming label/cosine and outgoing label/cosine."""
    labels = fan.labels
    budget = 2 - sum(map(angle, labels))
    if budget > 1:
        return None  # Three missing sectors or a free hinge may occur.
    if budget <= 0:
        return ()
    c, s = trig_ball(labels[0])
    rays = [(arb(1), arb(0), arb(0)), (c, s, arb(0))]
    for label, fold in zip(labels[1:], fan.folds, strict=True):
        hinge = _cos_ball(fold)
        previous, current = rays[-2:]
        tangent = tuple((x - c * y) / s for x, y in zip(previous, current))
        normal = tuple(x / s for x in cross(previous, current))
        c, s = trig_ball(label)
        sin_hinge = (1 - hinge * hinge).nonnegative_part().sqrt()
        rays.append(
            tuple(c * y + s * (hinge * t + sin_hinge * n) for y, t, n in zip(current, tangent, normal))
        )

    first, last = rays[0], rays[-1]
    gap = dot(first, last)
    result = []
    if len(labels) >= 3 and gap.contains(1) and _interval_convex(rays[:-1]) is not False:
        shared = _hinge(rays[-2], rays[1], labels[-1], labels[0])
        result.append((labels[-1], shared, labels[0], shared))
    if _interval_convex(rays) is False:
        return tuple(result)

    singles = _single_labels(gap, budget)
    if singles is None:
        return None
    for k in singles:
        if gap.overlaps(trig_ball(k)[0]):
            incoming = _hinge(last, rays[1], k, labels[0])
            outgoing = _hinge(rays[-2], first, labels[-1], k)
            result.append((k, incoming, k, outgoing))

    # With budget <= pi and strict positive curvature, two additional
    # sectors must both be < 2pi/3, so their possible labels are 3,4,5.
    for a, b in product((3, 4, 5), repeat=2):
        if angle(a) + angle(b) >= budget:
            continue
        ca, sa = trig_ball(a)
        cb, sb = trig_ball(b)
        if gap < ca * cb - sa * sb or gap > ca * cb + sa * sb:
            continue
        den = 1 - gap * gap
        if not den > 0:
            whole = arb(0, 1)
            result.append((b, whole, a, whole))
            continue
        mid = tuple(((cb - gap * ca) * x + (ca - gap * cb) * y) / den for x, y in zip(first, last))
        height = (1 - dot(mid, mid)) / den
        if height < 0:
            continue
        scale = height.nonnegative_part().sqrt()
        # The other small-circle intersection has the opposite orientation.
        extra = tuple(x + scale * y for x, y in zip(mid, cross(first, last)))
        if _interval_convex([*rays, extra]) is not False:
            incoming = _hinge(extra, rays[1], b, labels[0])
            outgoing = _hinge(rays[-2], extra, labels[-1], a)
            result.append((b, incoming, a, outgoing))
    return tuple(result)


@cache
def edge_possible(start_fan, end_fan):
    """False certifies a contradiction; the ordinary solver handles True."""
    left, right = _project(start_fan), _project(end_fan)
    if left == () or right == ():
        return False
    if left is None or right is None:
        return True
    return any(
        CATALOGUE.admits_edge(a, b) and x.overlaps(y) for _, _, a, x in left for b, y, _, _ in right
    )


class IntervalSurface(Surface):
    def __init__(self, facets):
        super().__init__(facets)
        for edge, start_fan in self.starts.items():
            if not edge_possible(start_fan, self.ends[edge]):
                raise Invalid("interval endpoint incompatibility")


def first_disk(layer, seed_frames, seed_word=FACE):
    raw = layer_patch(seed_word, layer["edge_words"], layer["corner_words"])
    edge_end = 1 + len(seed_word)
    # Each edge panel traverses its common edge opposite to the seed face.
    oriented = [raw[0]]
    for panel in raw[1:edge_end]:
        edges, labels = zip(*panel)
        oriented.append(tuple(zip(edges[:1] + edges[:0:-1], labels[1::-1] + labels[:1:-1])))
    oriented.extend(raw[edge_end:])
    return oriented_disk((oriented, None), seed_frames, join_coincident_rays=True)


# Grow along one edge with the fewest options
def bracelets(size=4):
    """The alternating 3-panel positions are acted on by the size-gon symmetries."""

    def representative(word):
        return min(
            tuple(word[(i + sign * j) % size] for j in range(size))
            for i in range(size)
            for sign in (-1, 1)
        )

    return sorted({representative(w) for w in product("TZ", repeat=size)})


def pivot(skin, reverse, *, words):
    best = None
    for edge in reversed(skin.starts) if reverse else skin.starts:
        raw = angular_menu(skin.starts[edge], skin.ends[edge])
        if raw is None:
            continue
        options = tuple(
            option
            for fold, word in raw
            if word in words
            if (option := candidate(skin, edge, fold, word)) is not None
        )
        if best is None or len(options) < len(best[1]):
            best = edge, options
            if not options:
                break
    return best
