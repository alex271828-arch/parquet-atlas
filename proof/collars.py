"""Local spherical-link tests for passes 01--16. See early.tex.

Every interval is an outer bound. Positive answers to the tests allow
further analysis, never certify existence. No list of bodies is read.
"""

from functools import cache
from itertools import combinations_with_replacement, product
from fractions import Fraction
from flint import arb, ctx, fmpq
from b_surface import (
    angle,
    cross,
    dot,
    trig_ball,
    tri_cos,
    sin_from_cos,
    interval_outer_link,
    rotations,
    spokes,
    REAL,
    ball,
    quad_domain,
    quad_step,
    _interval_convex,
    T,
    Z,
    B,
    A,
    quad_constraints,
)

Q = (3, 3, 3)
U = (4, 4)


def panels(words, bound):
    menu = {(k,) * k for k in range(3, bound + 1)}
    for w in words:
        if len(set(w)) > 1:
            menu |= rotations(w) | rotations(w[::-1])
    return sorted(menu)


def states(f, limit):
    costs = {k: angle(k) for k in range(3, limit + 1)}
    for size in (2, 3, 4):
        pool = [k for k in costs if angle(f) + costs[k] + (size - 1) * angle(3) < 2]
        for state in product(pool, repeat=size):
            sides = (angle(f), *(costs[k] for k in state))
            if 2 * max(sides) < sum(sides) < 2:
                yield state


def turn(f, s, x):
    if len(s) == 2:
        if x.overlaps(tri_cos(f, *s, False)):
            return tri_cos(f, *s[::-1], False)
        return
    if any(a + b * x < 0 for a, b in quad_constraints(f, s, trig_ball)):
        return
    cf, sf = trig_ball(f)
    ca, sa = trig_ball(s[0])
    cb, sb = trig_ball(s[1])
    cc, sc = trig_ball(s[2])
    t = ca * cf + sa * x * sf
    ell = (ca - t * cf) / sf
    h = sa * sin_from_cos(x)
    p = (cb - t * cc) / sc
    norm = ell * ell + h * h
    if not norm > 0:
        return arb(0, 1)
    disc = norm - p * p
    if disc < 0:
        return
    return (ell * p - h * disc.nonnegative_part().sqrt()) / norm


def middle(f, state, x, y):
    """Enclose the spokes at the middle corner. None certifies exclusion."""
    a, b = state[0], state[-1]
    if len(state) == 2:
        if x.overlaps(tri_cos(f, a, b, False)) and y.overlaps(tri_cos(f, b, a, False)):
            return (tri_cos(a, b, f, False),)
        return None
    cf, sf = trig_ball(f)
    ca, sa = trig_ball(a)
    cb, sb = trig_ball(b)
    u, v = (1, 0, 0), (cf, sf, 0)
    w = (ca, sa * x, sa * sin_from_cos(x))
    z = (cf * cb + sf * sb * y, sf * cb - cf * sb * y, sb * sin_from_cos(y))
    d = dot(w, z)
    if len(state) == 3:
        if not d.overlaps(trig_ball(state[1])[0]):
            return None
        rays = (u, w, z, v)
    else:
        p = trig_ball(state[1])[0]
        q = trig_ball(state[2])[0]
        den = 1 - d * d
        if not den > 0:
            return (arb(0, 1),) * 3
        h, k = (p - q * d) / den, (q - p * d) / den
        r = (1 - h * p - k * q) / den
        if r < 0:
            return None
        t = r.nonnegative_part().sqrt()
        mid = tuple(h * i + k * j + t * l for i, j, l in zip(w, z, cross(w, z)))
        rays = (u, w, mid, z, v)
    for i, ray in enumerate(rays):
        normal = cross(rays[i - 1], ray)
        if any(dot(normal, v) > 0 for v in rays):
            return None
    return tuple(
        (dot(rays[i], rays[i + 2]) - trig_ball(a)[0] * trig_ball(b)[0])
        / (trig_ball(a)[1] * trig_ball(b)[1])
        for i, (a, b) in enumerate(zip(state, state[1:]))
    )


def eave(f, state, x):
    """From the near spoke to the outer one. A triangle has just one spoke."""
    if state != Q:
        return (tri_cos(*state, f, False),)
    y = turn(f, state, x)
    return None if y is None else spokes(f, state, x, y)


def rim_menu(labels, folds):
    """Return outer label and fold intervals at the two ends of a chain.

    None means unrestricted. () excludes the chain. With at most two
    unfilled sectors, the unknown ray in the two-sector case is the
    exterior intersection of two circles. Keep uncertain boundaries.
    """
    budget = 2 - sum(map(angle, labels))
    if budget <= 0:
        return ()
    if budget > 1:
        return None
    c, s = trig_ball(labels[0])
    rays = [(arb(1), arb(0), arb(0)), (c, s, arb(0))]
    for i, x in enumerate(folds, 1):
        p, q = rays[-2:]
        tangent = [(a - c * b) / s for a, b in zip(p, q)]
        normal = [v / s for v in cross(p, q)]
        c, s = trig_ball(labels[i])
        y = sin_from_cos(x)
        rays.append(tuple(c * a + s * (x * b + y * d) for a, b, d in zip(q, tangent, normal)))
    u, v = rays[0], rays[-1]
    g = dot(u, v)
    if _interval_convex(rays) is False or g < trig_ball(60)[0]:
        return ()
    if not (-1 < g < 1):  # Includes the possibility of coincident rays
        return None
    out = []

    def add(a, b, w, z):
        p, t = trig_ball(a)
        q, l = trig_ball(b)
        ca, sa = trig_ball(labels[0])
        left = (dot(rays[1], w) - ca * p) / (sa * t)
        right = (dot(rays[-2], z) - c * q) / (s * l)
        row = (a, left, b, right, w is v)
        out.append(row)

    for j in range(3, 61):
        if not angle(j) < budget or g > trig_ball(j)[0]:
            break
        if g.overlaps(trig_ball(j)[0]):
            add(j, j, v, u)
    for a, b in product((3, 4, 5), repeat=2):
        if angle(a) + angle(b) >= budget:
            continue
        p, q = trig_ball(a)[0], trig_ball(b)[0]
        h = 1 - g * g
        if not h > 0:
            return None
        mid = tuple(((p - g * q) * i + (q - g * p) * j) / h for i, j in zip(u, v))
        square = (1 - dot(mid, mid)) / h
        if square < 0:
            continue
        k = square.nonnegative_part().sqrt()
        w = tuple(i + k * j for i, j in zip(mid, cross(u, v)))
        if _interval_convex([*rays, w]) is not False:
            add(a, b, w, w)
    return tuple(out)


def chain_test(belt, folds, closed, book):
    """Match oriented arcs across shared tips. Keep all supported block choices."""

    @cache
    def neighbors(k):
        return {w[1] for w in book if w[0] == k}

    @cache
    def edge(a, b):
        return tuple(w[:1:-1] for w in book if w[:2] == (a, b))

    @cache
    def corner(a):
        return tuple(w[1:] for w in book if w[0] == a)

    slots = [] if closed else [([(0, h) for h in neighbors(belt[0][0])], None)]
    for i, st in enumerate(belt):
        for j, k in enumerate(st[1:-1]):
            slots.append((corner(k), folds[i][j]))
        if closed or i + 1 < len(belt):
            slots.append((edge(st[-1], belt[(i + 1) % len(belt)][0]), folds[i][-1]))
        else:
            slots.append(([(h, 0) for h in neighbors(st[-1])], folds[i][-1]))
    n = len(slots)

    def options(labels, folds):
        opts = rim_menu(labels, folds)
        if opts is None:
            if len(labels) == 2:
                d = folds[0]
                return [((*labels, d), (*labels[::-1], d))]
            return [(None, None)]
        return [(o[:2], o[2:4]) for o in opts]

    @cache
    def tips(labels, indices):
        return options(labels, tuple(slots[k % n][1] for k in indices))

    def join(arc, l, r):
        if l is None or r is None:
            return True
        if len(l) == 3 or len(r) == 3:
            if len(arc) != 2 or len(l) == len(r):
                return True
            (u, v, d), (b, y) = (l, r) if len(l) == 3 else (r, l)
            return any(interval_outer_link((a, u, v), (y, d)) is not False for a in neighbors(b))
        a, x = l
        b, y = r
        if len(arc) == 2:
            return b in neighbors(a) and x.overlaps(y)
        for i, j in product(neighbors(a), neighbors(b)):
            if len(arc) == 3:
                if interval_outer_link((i, arc[1], j), (x, y)) is not False:
                    return True
            elif len(arc) == 4:
                for (_, c), (d, _) in product(options((i, arc[1]), (x,)), options((arc[2], j), (y,))):
                    if join(arc[1:3], c, d):
                        return True
            else:
                return True
        return False

    # tips() retains every pair for this entire call. Using its identity
    # as a cache key avoids rounding an interval to make a hash.
    memo = {}

    def match(arc, l, r):
        k = arc, id(l), id(r)
        if k not in memo:
            memo[k] = join(arc, l, r)
        return memo[k]

    anchors = [i for i, (d, x) in enumerate(slots) if all(len(w) > 1 for w in d)]
    if len(anchors) < 2:
        return True
    rows = []
    for l, r in zip(anchors, anchors[1:] + ([anchors[0] + n] if closed else [])):
        arr = []
        for path in product(*(slots[i % n][0] for i in range(l, r + 1))):
            cuts = [i for i, w in enumerate(path) if len(w) > 1]
            ends = [
                tips(
                    (path[a][-1],) + tuple(w[0] for w in path[a + 1 : b + 1]),
                    tuple(range(l + a + 1, l + b + 1)),
                )
                for a, b in zip(cuts, cuts[1:])
            ]
            for t in product(*ends):
                if all(match(path[i], u[1], v[0]) for i, u, v in zip(cuts[1:], t, t[1:])):
                    arr.append((path[0], path[-1], t[0][0], t[-1][1]))
        if not arr:
            return False
        rows.append(arr)
    while True:
        total = sum(map(len, rows))
        for i in range(len(rows) if closed else len(rows) - 1):
            L = rows[i]
            j = (i + 1) % len(rows)
            R = rows[j]
            left = set()
            right = set()
            for a, (_, x, _, u) in enumerate(L):
                for b, (y, _, v, _) in enumerate(R):
                    if a in left and b in right:
                        continue
                    if x == y and match(x, u, v):
                        left.add(a)
                        right.add(b)
            if not left:
                return False
            rows[i] = [L[a] for a in left]
            rows[j] = [R[b] for b in right]
        if total == sum(map(len, rows)):
            return True


# Section 6. High labels flanking one or more smaller corners.
def singles(words, f, high=12, limit=12):
    menu = panels(words, 60)

    @cache
    def neighbors(a):
        return sorted({w[1] for w in menu if w[0] == a})

    def possible(l, a, r, x, y):
        m = middle(f, a, x, y)
        if m is None:
            return False
        u, v = eave(high, l, x), eave(high, r, y)
        if u is None or v is None:
            return False
        return chain_test((l[::-1], a, r), (u[::-1], m, v), False, menu)

    def value(l, cell):
        if l != Q:
            return tri_cos(high, *l, False)
        lo, hi = cell
        return arb((lo + hi) / 2, (hi - lo) / 2)

    def split(l, a, r, xx, yy, depth=0):
        x, y = value(l, xx), value(r, yy)
        if not possible(l, a, r, x, y):
            return False
        if l != Q and r != Q or depth == 20:
            return True
        left = l == Q and (r != Q or xx[1] - xx[0] >= yy[1] - yy[0])
        lo, hi = xx if left else yy
        mid = (lo + hi) / 2
        return any(
            split(l, a, r, part if left else xx, yy if left else part, depth + 1)
            for part in ((lo, mid), (mid, hi))
        )

    roots = list(states(high, limit))
    assert [s for s in roots if len(s) > 2] == [Q]
    window = (-5 / 32, 5 / 32)
    out = []
    for a in states(f, limit):
        for l, r in combinations_with_replacement(roots, 2):
            if l[0] in neighbors(a[0]) and r[0] in neighbors(a[-1]):
                if split(l, a, r, window, window):
                    out.append((l, a, r))
    return out


def isolated(words):
    """The four isolated low labels. Check the bounds before using the truncation."""
    limit = arb.cos_pi_fmpq(fmpq(1, 10))
    assert trig_ball(3)[1] * arb.sin_pi_fmpq(fmpq(1, 10)) > arb.sin_pi_fmpq(fmpq(1, 12))
    for h, flanks, book in [(12, (3, 4), words[5:]), (30, (3, 5), words)]:
        c, s = trig_ball(h)
        assert (1 + c) / (arb(3).sqrt() * s) < arb(5) / 32
        for a in states(h, h):
            if len(a) == 2:
                assert abs(tri_cos(h, *a, False)) < limit
        for f in flanks:
            assert singles(book, f, h, h) == [(U, U, U)]
    for h in (12, 30):
        for a in states(h, h):
            if a[0] in (4, 12) and a != U:
                assert not tri_cos(h, *a, False).contains(0)


def double_tilt():
    """Two consecutive raised 55 panels would pin incompatible folds
    at the end of the spoke between the two intervening sectors."""
    t = -(arb(2) / 3).sqrt()
    x, y, z = middle(5, (3,) * 4, t, t)
    assert y < 0
    u = middle(5, (4, 3, 3), arb(0), t)[-1]
    N = (3, 6, 12, 30)

    def admitted(l, d):
        return interval_outer_link(l, d) is not False

    choices = []
    for v in (x, z):
        assert [(i, j) for i, j in product(N, repeat=2) if admitted((i, j), (v,))] == [(3, 3)]
        assert [i for i in N if admitted((i, 3, 3), (u, v))] == [3]
        tip = rim_menu((3, 3, 3), (u, v))
        assert tip and all(i == 3 for _, _, i, _, _ in tip)
        choices.append([d for _, _, _, d, _ in tip])
    assert not admitted((6, 6), (y,))
    for side in choices:
        for d in side:
            assert all(
                (i, j) == (3, 3) or not admitted((i, 3, j), (d, y)) for i, j in product(N, (3, 6))
            )
    assert all(not admitted((3, 3, 3, 3), (a, y, b)) for a, b in product(*choices))


def arms30(words):
    """Check all nonsingleton gaps between 30s in the full dictionary."""
    labels = range(3, 61)
    A = {i: angle(i) for i in labels}
    c, s = ({k: trig_ball(k)[a] for k in labels} for a in (0, 1))
    adj = {k: set() for k in labels}
    W = panels(words, 60)
    for w in W:
        adj[w[0]].add(w[1])
    assert {w for w in W if w[:2] == (3, 3)} == {T, Z}
    assert {w for w in W if w[:3] == (3, 3, 3)} == {T}
    V, P, M = (4, 3, 3), (3, 3, 3, 3), (3, 4, 3)
    assert adj[3] == {3, 6, 12, 30} and adj[4] == {4, 12} and adj[5] == {5, 30}

    @cache
    def runs(f):
        return tuple(states(f, 60))

    def d(f, a, b):
        return tri_cos(f, a, b, False)

    sin = sin_from_cos

    def gap(f, a, b, x, y):
        return (
            c[f] * c[a] * c[b]
            + s[f] * (s[a] * c[b] * x + c[a] * s[b] * y)
            + s[a] * s[b] * (sin(x) * sin(y) - c[f] * x * y)
        )

    def pair(a, b, x):
        return c[a] * c[b] + s[a] * s[b] * x

    def step(f, w, x):
        y = turn(f, w, x)
        return arb(0, 1) if y is None else y

    def spoke(f, a, m, b, y):
        return (pair(f, b, y) - c[a] * c[m]) / (s[a] * s[m])

    def can(w, g):
        free = 2 - sum(A[i] for i in w)
        if free <= 0:
            return False
        if free > 1 or len(w) > 2 and g.overlaps(arb(1)):
            return True
        if any(
            A[i] + A[j] < free and not g < c[i] * c[j] - s[i] * s[j]
            for i, j in product((3, 4, 5), repeat=2)
        ):
            return True
        return any(A[i] < free and g.overlaps(c[i]) for i in labels)

    def cover(test, *box, depth=0):
        if test(*(a.union(b) for a, b in box)):
            return
        assert depth < 35, (test, box)
        j = max(range(len(box)), key=lambda j: float(box[j][1] - box[j][0]))
        a, b = box[j]
        mid = (a + b) / 2
        for h in [(a, mid), (mid, b)]:
            cover(test, *box[:j], h, *box[j + 1 :], depth=depth + 1)

    @cache
    def rad(i):
        return arb.pi() * i / 180

    r = (arb.pi() / 30).tan() / arb(3).sqrt()
    variable = (-r).union(r)
    assert r < rad(86).cos() and -r > rad(94).cos()
    folds = {w: (d(30, *w) if len(w) == 2 else variable) for w in runs(30)}
    assert set(folds) == {(3, 6), (6, 3), (3, 7), (7, 3), T, U}
    zero = arb(0)
    tilted = -(arb(2) / 3).sqrt()

    R = tri_cos(30, 6, 3, True)
    assert quad_domain(30, Q) == (-R, R) and tri_cos(6, 30, 3, True) == R
    assert tri_cos(30, 3, 6, True) == -R

    # Project the state at the first 5 or 6 onto its 30 edge.
    def enters(f, w, lo, hi):
        if len(w) == 2:
            z = d(f, *w)
            if z < ball(lo) or z > ball(hi):
                return False
            x = tri_cos(f, *w, True)
            return not (REAL.lt(x, lo) or REAL.gt(x, hi))
        if len(w) == 4:
            return True
        x, y = quad_domain(f, w)
        return REAL.lt(x, hi) and REAL.lt(lo, y)

    for f in (5, 6):
        a = REAL(0)
        assert tri_cos(f, *U, True) == 0
        assert quad_step(f, V, (a, REAL(1)), True)[0] == -(REAL(2) / 3).sqrt()
        b = tri_cos(30, 7, 3, True)
        for choices, lo, hi, targets in [
            (adj[4], a, a, {U, V}),
            ({7}, b, b, set()),
            (
                adj[3] | adj[6],
                -R,
                R,
                {T, M, (3, 5, 3), (6, 3, 3), P} if f == 5 else {T, M, (3, 5, 3), (30, 3)},
            ),
        ]:
            live = {w for w in runs(f) if w[0] in choices and enters(f, w, lo, hi)}
            assert live == targets, (f, choices, live)
    # Join at the opposite 6 of a 66 gap. Join at the middle 5 of a 555 gap.
    arms = [(U, zero), (V, tilted)]

    def join(f, other):
        return {
            (w, v, q)
            for (w, x), (q, y), v in product(arms, other, runs(f))
            if v[0] in adj[w[-1]] and v[-1] in adj[q[0]] and middle(f, v, x, y) is not None
        }

    six = join(6, folds.items())
    five = join(5, [(U, zero), (V[::-1], tilted)])
    assert six == {(U, U, U), (V, V[::-1], U), (V, M, T)}, six
    assert five == {(U, U, U), (V, V[::-1], U), (U, V, V[::-1]), (V, P, V[::-1])}, five
    # The unique mixed case cannot continue on the 6-30 edge.
    y = step(6, M, tilted)
    z = step(30, T, y)
    u = spoke(6, *M, tilted)
    v = spoke(30, *T, z)
    for i in adj[4]:
        assert not can((i, 6), pair(i, 6, u))
        for j in adj[3]:
            assert not can((i, 3, j), gap(3, i, j, u, v))
    # The two arms of Hp at a 30 bordered by 5 and 6.
    for shoulder in (4, 5):
        for S in [(3, 6), (6, 3)]:
            x = d(30, *S)
            y = d(30, *S[::-1])
            u = d(*S, 30)
            v = spoke(5, 3, shoulder, 3, step(5, (3, shoulder, 3), x))

            def possible(w, a, b, u, v):
                if w == T:
                    return can((a, 3, b), gap(3, a, b, u, v))
                return can((a, w[-1]), pair(a, w[-1], u)) and can((b, w[2]), pair(b, w[2], v))

            if S[0] == 3:
                assert not any(
                    possible(w, i, j, u, v) for w, i, j in product((T, Z), adj[6], adj[shoulder])
                )
            else:
                pairs = [w for w in W if w[:2] == (6, 3)]
                for m in (3, 4, 5):
                    q = spoke(6, 3, m, 3, step(6, (3, m, 3), y))
                    for w, g, i, j in product(pairs, (T, Z), adj[shoulder], adj[m]):
                        assert not (possible(w, g[-1], i, u, v) and possible(g, w[-1], j, u, q))

        # The next 3 of the corner-only panel forces the panel to be T.
        def test_Q(x):
            y = step(30, T, x)
            if not y.is_finite():
                return False
            u = spoke(30, *T, y)
            v = spoke(5, 3, shoulder, 3, step(5, (3, shoulder, 3), x))
            for i, j in product(adj[3], adj[shoulder]):
                if possible(Z, i, j, u, v):
                    return False
                if not possible(T, i, j, u, v):
                    continue
                g = gap(3, i, j, u, v)
                if i != 3 or j != shoulder or not g < c[6]:
                    return False
                N = [n for n in labels if g.overlaps(c[n])]
                if any(adj[n] != {n} for n in N):
                    return False
                p = spoke(30, *T, x)
                for m in (3, 4, 5):
                    q = spoke(6, 3, m, 3, step(6, (3, m, 3), y))
                    for w, a, b in product((T, Z), adj[3], adj[m]):
                        if not possible(w, a, b, p, q):
                            continue
                        if a != 3:
                            return False
                        h = gap(3, a, b, p, q) if w == T else pair(a, 6, p)
                        for n in N:
                            if h.overlaps(c[n]):
                                return False
            return True

        cover(test_Q, (-r, r))
    # Both nonrectangular 30s of Hp.
    L, H = (rad(86), rad(94)), (rad(177), rad(180))

    def test_p(x, y):
        return middle(5, P, x.cos(), y.cos()) is None

    cover(test_p, L, (zero, H[0]))
    J = (rad(106), rad(111))
    for w, (a, b) in ((T, J), ((6, 3, 3), H)):

        def test(x):
            y = step(5, w, x)
            return y < a.cos() and (b is H[1] or y > b.cos())

        cover(test, (-r, r))
    for X, Y in product((J, H), repeat=2):
        for w in runs(5):
            if w[0] in adj[3] and w[-1] in adj[3]:
                cover(lambda a, b: middle(5, w, a.cos(), b.cos()) is None, X, Y)


# Section 7. The mixed octagon, including the pentagon obstruction.
def join(L, R):
    if L is None or R is None:
        return L != () and R != ()
    return any(
        (i == j or {i, j} <= {3, 6, 12} or {i, j} == {4, 12}) and x.overlaps(y)
        for _, _, i, x, _ in L
        for j, y, _, _, _ in R
    )


def reverse_menu(menu):
    # Exchange the two ENDS, not just the order of the rows.
    if menu is None:
        return None
    return tuple((c, d, a, b, e) for a, b, c, d, e in menu)


def free_at_12(x, m):
    # Equal-side and mixed-side spokes at 6, then mixed-side and
    # equal-side spokes at 12. m=2 denotes a trivalent 35 at the 6.
    if abs(x) > 2 / arb(3).sqrt() - 1:
        return False
    z = turn(12, Q, x)
    if z is None:
        return False
    b, a = spokes(12, Q, x, z)
    if m == 2:
        if not x.overlaps(tri_cos(6, 3, 5, False)):
            return False
        d = tri_cos(3, 5, 6, False)
        v = None
    else:
        state = (3, m, 3)
        y = turn(6, state, x)
        if y is None:
            return False
        d, v = spokes(6, state, x, y)

    @cache
    def menu(L, F):
        return rim_menu(L, [(v, d, b, a)[j] for j in F])

    @cache
    def panels(i, j, l, r):
        t = menu((i, 3, j), (l, r))
        L, R = menu((i, 6), (l,)), menu((6, j), (r,))
        return ((t, t), (L, R)) if join(L, R) else ((t, t),)

    @cache
    def far_ends(i, n):
        return [L for j in (3, 6, 12) for L, R in panels(i, j, n, n) if L != ()]

    tri = [(3, 3), (3, 6), (6, 3), (6, 6), (12, 12)]
    six = tri if m == 3 else [(0, j) for j in ((4, 12) if m == 4 else (5,))]
    for (h, i), (j, k) in product(six, tri):
        for L, R in panels(i, j, 1, 2):
            if L == () or R == ():
                continue
            if not any((j, k) != (3, 3) or join(R, V) for V in far_ends(k, 3)):
                continue
            if m != 3 or any((h, i) != (3, 3) or join(reverse_menu(L), V) for V in far_ends(h, 0)):
                return True
    return False


def cover(test, a, b, k):
    depth = count = 0
    stack = [(a, b, k)]
    while stack:
        l, r, n = stack.pop()
        x = arb(fmpq(l, 2**n)).union(arb(fmpq(r, 2**n)))
        if test(x):
            if n >= 44:
                raise ArithmeticError((test, x))
            stack.extend(((l * 2, l + r, n + 1), (l + r, r * 2, n + 1)))
        else:
            count += 1
            depth = max(depth, n - k)
    return count, depth


def corner_options(i):
    return {3: (3, 6, 12), 4: (4, 12), 6: (3, 6, 12), 12: (3, 4, 6, 12)}.get(i, (i,))


def fixed_arms():
    from b_surface import quad_step

    def stars(f, degree, end):
        for s in product(range(3, end + 1), repeat=degree - 1):
            w = tuple(map(angle, (f, *s)))
            if 2 * max(w) < sum(w) < 2:
                yield s

    six = [*stars(6, 3, 60), *stars(6, 4, 5)]
    # A 12 with a free 333 arm can meet a trivalent 6 only in 35.
    r = 2 / arb(3).sqrt() - 1
    assert [
        s
        for s in six
        if len(s) == 2
        and s[0] in corner_options(3)
        and s != (12, 3)
        and not abs(tri_cos(6, *s, False)) > r
    ] == [(3, 5)]
    kept = {}
    for i, j in stars(12, 3, 11):
        x = tri_cos(12, i, j, False)
        for state in six:
            a, b = state[0], state[-1]
            if a not in corner_options(i):
                continue
            if len(state) == 2:
                if not x.overlaps(tri_cos(6, *state, False)):
                    continue
                y = tri_cos(6, b, a, False)
            else:
                if (i, j) == (6, 3) and state == (3, 4, 3):
                    continue  # forbidden diagonal equality at x=r
                out = quad_step(6, state, (x, sin_from_cos(x)), False)
                if out is None:
                    continue
                y = out[0]
            u, v = spokes(6, state, x, y)
            w = tri_cos(i, j, 12, False)
            if (i, a) == (3, 3):
                tip = [
                    (h, k)
                    for h, k in product(corner_options(state[1]), corner_options(j))
                    if rim_menu((h, 3, k), (u, w)) != ()
                    or join(rim_menu((h, 6), (u,)), rim_menu((6, k), (w,)))
                ]
                if not tip:
                    continue
                assert tip == [(3, 3)]
            if (i, j) == (6, 3):
                # The 33 panel between the two 12s forces the next
                # label on both meeting panels to be 3 (even-arm test).
                if a == 12:
                    continue  # no consecutive 12,6,3
                assert a == 3 and state == T
                # Only the alternating quadrangle can give 3,6,3 here.
                assert all(rim_menu((6, k), (u,)) == () for k in corner_options(3))
                continue
            kept[(i, j), state] = y, u, v
    assert set(kept) == {
        ((3, 6), T),
        ((4, 4), (4, 4)),
        ((4, 4), (4, 3, 3)),
        ((5, 4), (5, 5)),
        ((5, 4), (5, 3, 3)),
    }
    for key, (y, u, v) in kept.items():
        assert all(not y.overlaps(z) for other, (z, _, _) in kept.items() if key != other)
        if key != ((3, 6), T):
            assert y > -r or y < -arb(1) / 3
    return kept


def pentagon_corner(u, v):
    assert v < 0  # a single 3 at the end of the central T would require +1/3
    assert all(rim_menu((5, j), (u,)) == () for j in (6, 12))
    assert rim_menu((6, 3, 6), (v, v)) == ()
    (end,) = rim_menu((6, 6), (v,))
    assert end[0] == end[2] == 5
    g = trig_ball(5)[0] / 2 + trig_ball(5)[1] * trig_ball(3)[1] * u
    assert all(not g.overlaps(trig_ball(j)[0]) for j in range(3, 61))
    fixed = tri_cos(5, 12, 4, False)

    def possible(x):
        for h in range(3, 8):
            chain = rim_menu((3, 5, h), (u, x))
            if chain == ():
                continue
            if not any(
                interval_outer_link((a, 5, b), (x, fixed)) is not False
                for a, b in product(corner_options(h), corner_options(12))
            ):
                continue
            if chain is None:
                return True
            for i, y, _, _, _ in chain:
                for a in corner_options(i):
                    if interval_outer_link((a, 3, 6), (y, v)) is not False:
                        return True
                    if any(interval_outer_link((a, 3, 3, b), (y, v, v)) is not False for b in (3, 6)):
                        return True
                    if interval_outer_link((a, 6, 5), (y, end[1])) is not False:
                        return True
        return False

    return cover(possible, -1, 1, 0)


def mixed_octagon():
    with ctx.workprec(128):
        fixed = fixed_arms()
        leaves = {m: cover(lambda x: free_at_12(x, m), -5, 5, 5) for m in (2, 4, 5, 3)}
        roof = pentagon_corner(*fixed[(5, 4), (5, 3, 3)][1:])

        return leaves, roof


# Section 8. The upper support.
def houses():
    def cos(d):
        return arb.cos_pi_fmpq(fmpq(d, 180))

    c = {j: arb.cos_pi_fmpq(fmpq(j - 2, j)) for j in range(3, 13)}
    s = {j: arb.sin_pi_fmpq(fmpq(j - 2, j)) for j in range(3, 13)}
    q = -(1 / (2 * arb(3).sqrt()) + 1 / arb(2).sqrt())
    assert cos(149) > q * s[6] > cos(150) and cos(119) > q * s[12] > cos(120)

    def d(f, a, b):
        return (c[b] - c[f] * c[a]) / (s[f] * s[a])

    def angle(j):
        return 1 - Fraction(2, j)

    x, y = d(12, 3, 5), d(12, 5, 3)
    assert 286 < 1000 * x < 287 and 488 < 1000 * y < 489
    for f in (3, 4, 6):
        for a, b in product((3, 4, 5), repeat=2):
            if angle(f) < angle(a) + angle(b) < 1:
                assert all(not d(f, a, b).overlaps(z) for z in (x, y))
    c[0] = arb(1)
    for z, j, i, k in ((x, 3, 10, 11), (x, 6, 3, 4), (x, 12, 0, 3), (y, 5, 4, 5)):
        gap = -(1 + arb(6).sqrt()) * c[j] / 4 + s[j] * (
            (arb(3).sqrt() - arb(2).sqrt()) * z / 4 - (1 - z * z).sqrt() / 2
        )
        assert c[i] > gap > c[k]


# Section 9. Remaining eaves on K.
K = (6, 6, 12, 4, 4, 12)
BUDGET = panels([A, Z, B, K], 60)


@cache
def edge(a, b):
    return any(w[:2] == (a, b) for w in BUDGET)


def arm(e, c, x):
    y, z = turn(6, c, x), turn(12, e, x)
    if y is None or z is None:
        return
    return e, c, z, y, spokes(12, e, x, z)[::-1], spokes(6, c, x, y)


def roof(l, r):
    e, c, z, y, a, b = l
    f, d, w, t, g, h = r
    if not y.overlaps(t):
        return
    belt = (e[::-1], c, d[::-1], f)
    sp = (a, b, h[::-1], g[::-1])
    if chain_test(belt, sp, False, BUDGET):
        return belt, sp, z, w


FIVE = (3, 3, 3, 3)


@cache
def floor_states():
    return tuple(states(4, 60))


def floor(j, x):
    for st in floor_states():
        if not edge(j, st[0]):
            continue
        if j == 6 and st == (6, 3, 3):
            continue  # exact open endpoint, see prove_k
        if st == FIVE:
            yield st, None, None
            continue
        y = turn(4, st, x)
        if y is None:
            continue
        yield st, y, spokes(4, st, x, y)


def floorpairs(g):
    belt, sp, u, v = g
    for a, y, l in floor(belt[0][0], u):
        for b, z, r in floor(belt[-1][-1], v):
            if a > b:
                continue  # called only on identical arms
            if not edge(a[-1], b[-1]):
                continue
            if y is not None and z is not None and not y.overlaps(z):
                continue
            yield a, b, y, z, l, r


def tryfloor(g, key, level=24):
    belt, sp, u, v = g
    a, b, y, z, l, r = key

    def test(j, k):
        t = arb(2 * j + 1, 1) / 2 ** (k + 1)
        d = y if y is not None else z if z is not None else 2 * t * t - 1
        L = l if l else middle(4, a, u, d)
        R = r if r else middle(4, b, v, d)
        if not L or not R:
            return False
        if not chain_test(belt + (b, a[::-1]), sp + (R, L[::-1]), True, BUDGET):
            return False
        # A depth limit preserves the candidate. finish() must reject
        # the proof if even a single possible floor remains.
        if l or r or k >= level:
            return True
        return test(2 * j, k + 1) or test(2 * j + 1, k + 1)

    return test(0, 0)


def prove_k(depth=26):
    """An arm is read from a 12--6 edge toward each of the two equal-label edges."""
    bound = 2 / arb(3).sqrt() - 1
    # Open boundaries at x = +-r. The rejected state 633 at a floor
    # would have to start at r whenever its eave is read as 36.
    r = tri_cos(12, 6, 3, True)
    sine = (1 - r * r).sqrt()
    assert tri_cos(12, 3, 6, True) == -r
    assert quad_step(6, (3, 4, 3), (r, sine), True) is None
    assert quad_step(4, (6, 3, 3), (r, sine), True) is None
    assert quad_step(6, Q, (-r, sine), True)[0] == -r
    assert quad_step(12, Q, (-r, sine), True) is None
    fixed = []
    flex = []
    for e, c in product(states(12, 11), states(6, 60)):
        if not edge(e[0], c[0]):
            continue
        if len(e) == 2:
            if e == (6, 3) and c == (3, 4, 3):
                continue
            x = tri_cos(12, *e, False)
        elif len(c) == 2:
            x = tri_cos(6, *c, False)
        else:
            if arm(e, c, arb(0, bound.upper())):
                flex.append((e, c))
            continue
        row = arm(e, c, x)
        if row:
            fixed.append(row)
    assert flex == [(Q, (3, k, 3)) for k in (3, 4, 5)]
    # A fixed and a free arm would determine the free arm uniquely
    # by traversing its 6 in reverse. Check the whole roof at that value.
    for l in fixed:
        for e, c in flex:
            if l[:2] == ((3, 6), Q) and c == Q:
                continue  # x=-r on the free arm
            x = turn(6, c, l[3])
            if x is None or abs(x) > bound:
                continue
            other = arm(e, c, x)
            assert not other or not roof(l, other)
    cases = []

    def finish(l):
        g = roof(l, l)
        assert g
        for p in floorpairs(g):
            if tryfloor(g, p):
                raise ArithmeticError(("undecided K floor", l[:2], p[:2], l[2]))

    for l in fixed:
        for other in fixed:
            if l[:2] > other[:2] or not roof(l, other):
                continue
            assert l[:2] == other[:2]
            cases.append(l[:2])
            if l[0] == (4, 4):
                continue
            if l[:2] == ((5, 4), (5, 3, 3)):
                assert rim_menu((5, 12), (l[4][0],)) == ()
                pentagon_corner(*l[-1])
            else:
                finish(l)

    # Bound the three maps to the fold on 6--6. Each is one-to-one
    # by reversibility. Disjoint images force identical flexible arms.
    assert set(cases) == {
        (U, U),
        (U, (4, 3, 3)),
        ((5, 4), (5, 3, 3)),
        ((3, 6), Q),
        ((6, 3), (12, 3)),
        ((6, 3), Q),
    }

    def image(e, c):
        values = []
        for i in range(512):
            x = arb(2 * i + 1, 1) / 512 * 5 / 32 - arb(5) / 32
            if abs(x) > bound:
                continue
            row = arm(e, c, x)
            if row:
                values.append(row[3])
        y = values[0]
        for v in values[1:]:
            y = y.union(v)
        return y

    images = [image(e, c) for e, c in flex]
    assert all(not x.overlaps(y) for i, x in enumerate(images) for y in images[:i])
    census = []
    for e, c in flex:
        blocks = []

        def cell(l, r, h):
            return arb(l + r, r - l) / 2**h * 5 / 32 - arb(5) / 32

        def split(i, h):
            x = cell(i, i + 1, h)
            if abs(x) > bound:
                return
            l = arm(e, c, x)
            if not l or not roof(l, l):
                return
            if h < depth:
                split(2 * i, h + 1)
                split(2 * i + 1, h + 1)
            elif blocks and blocks[-1][1] == i:
                blocks[-1][1] += 1
            else:
                blocks.append([i, i + 1])

        split(0, 0)
        for i, j in blocks:
            finish(arm(e, c, cell(i, j, depth)))
        census.append((c, len(blocks), sum(j - i for i, j in blocks)))
    return len(fixed), cases, census


def check(words):
    with ctx.workprec(160):
        isolated(words)
        arms30(words)
        double_tilt()
        mixed_octagon()
        houses()
        assert [w for w in words if len(set(w)) > 1][16:] == [B, Z, A]
        assert words[12] == K
        return prove_k()
