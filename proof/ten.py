"""Pass C10 as the complementary supports on the decagon fans.

Reduction preserves every decagon. The ambient search in decagon.search
allows B throughout and imposes no surviving-B condition. It therefore
also covers a map whose last B disappears when it is developed. Keep the
whole unpaired list before pass B's positive-length and one-B tests.

The interval and algebraic checks for the continuous-ring lemmas are
below. We use the same crown, fan reduction and support-function lemmas
as for B. The isolated alternating crown on a single facet occurs from
its opposite seat. This is checked explicitly.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import chain, combinations_with_replacement, product
from pathlib import Path
from tempfile import TemporaryDirectory

import b_caps as K
import decagon as D
import phase
from b_caps import Tip, scale, sector_menu, sub, triangle_ray
from b_inverse import cycles
from b_surface import (
    REAL,
    angle,
    ball,
    boundary_transfer,
    c,
    dot,
    quad_domain,
    quad_step,
    s,
    spokes,
)
from flint import arb, ctx
from reduction import (
    CoreTopology,
    base,
    contract,
    dart_actions,
    insert_bevels,
    load_maps,
    polygons_code,
    restore,
    sites,
    unsaturate,
    valid,
)

# The two continuous-fold arguments. A monomer is (3,4,3), a dimer
# consists of (3,3,4) followed by its reverse.

MONOMER, DIMER, LABELS = D.M, D.D, D.LABELS
WORDS = D.W
ADJACENT = {(w[0], w[1]) for w in WORDS}
LO, HI = quad_domain(10, DIMER)


@cache
def _endpoint(t):
    """Use the limiting direction at either end and the strict branch inside."""
    if not t or t == 1:
        x = HI if t == 1 else LO
        return ball(x), ball(boundary_transfer(10, DIMER, x))
    x = ball(LO) + (ball(HI) - ball(LO)) * t.numerator / t.denominator
    return x, K.interval_transfer(10, DIMER, (x, (1 - x * x).sqrt()))[0]


def _uniform():
    """Isolate both alternating folds on the all-three-triangle ring.

    Every base panel has two 3's, hence is T or Z. If any middle panel
    has a far 6, there is a single-gap equation. Otherwise all middle
    panels are triangles. The two ends of each third edge have a common
    fold, eliminated in K.polynomials by the two Gram determinants.
    Recompute the physical branch at every isolant, ignoring conjugates
    only when certified incompatible.
    """
    count = Counter()
    fixed = D.symmetric_fold()
    assert boundary_transfer(10, D.Q, fixed) == fixed
    exact_u = (1 - c(10)) / 2 - s(10) * s(3) * fixed

    def root_test(poly, x, pairs, far):
        if any(far):
            # At most one far 6 on one parity. At least five middle
            # triangles remain and none can match its opposite edge.
            count["one_parity"] += 1
            assert not pairs and sum(bool(v) for v in far) == 1
            assert set(next(v for v in far if v)) == {("T", 3, 6, 5), ("T", 6, 3, 5)}
        elif len(pairs) == 1:
            # Reading the triangular apex from its other end reverses
            # the ordered pair, which is unavailable.
            count["asymmetric"] += 1
            ((a, p, b, q),) = pairs
            assert (a == "T3" and p != p[::-1]) or (b == "T3" and q != q[::-1])
        else:
            # Only the fixed point is left. Adjacent basal panel kinds
            # must agree, giving precisely the two starts in D.anti.
            count["symmetric"] += 1
            value = REAL(0)
            for coeff in reversed(poly):
                value = value * exact_u + coeff
            assert value == 0 and x.overlaps(ball(exact_u))
            # Prove that the exact root and the isolated root coincide.
            # Interval overlap alone would not suffice.
            hull = x.union(ball(exact_u))
            derivative = arb(0)
            for j in range(len(poly) - 1, 0, -1):
                derivative = derivative * hull + j * poly[j]
            assert not derivative.contains(0)
            assert all(a == b and p == q for a, p, b, q in pairs)
            assert {a for a, p, b, q in pairs} == {"T3", "Z"}

    report = K.isolate(10, LABELS, check_root=root_test)
    assert count["symmetric"] == 1
    return dict(polynomials=report["polynomials"], physical_roots=report["physical_isolants"], **count)


def angular_sums(budget, labels=LABELS):
    return {
        sum(map(angle, fan))
        for degree in range(1, 4)
        for fan in combinations_with_replacement(labels, degree)
        if sum(map(angle, fan)) < budget
    }


def hinge(fan, x):
    """Cosine of the ascending hinge on the 3-side of a monomer or dimer end."""
    a, b, k = fan
    y, _ = quad_step(10, fan, (x, (1 - x * x).sqrt()), True)
    return (c(10) * c(k) + s(10) * s(k) * y - c(a) * c(b)) / (s(a) * s(b))


def _all_dimer_middle():
    """Eliminate a middle trapezoid, including its isolated pentagonal apex."""
    half, ss = REAL(1) / 2, s(3)
    lower, upper = [(s(10) * y - half**2) / ss**2 for y in quad_domain(10, DIMER[::-1])]
    assert lower == -1 and REAL.lt(upper, -ss)
    assert REAL.lt(half**2 + ss**2 * upper, c(5))  # Z side and 6 middle angle
    # At a triangular edge-panel apex, two 6's leave less than 60
    # degrees. Their rays do not coincide, since |g| > sin(60 degrees).
    assert REAL.gt(-half / 2 - ss**3 * upper, 0)
    mixed_squared_chord = ss**2 + REAL(9) / 4 * upper**2
    assert REAL.gt(mixed_squared_chord, 2)
    g = -((5 - 8 * c(5)) / 9).sqrt()
    assert ss**2 + REAL(9) / 4 * g * g == 2 - 2 * c(5) and REAL.lt(lower, g) and REAL.lt(g, upper)
    y = (ss**2 * g + half**2) / s(10)
    x = quad_step(10, DIMER[::-1], (y, (1 - y * y).sqrt()), True)[0]
    assert hinge(DIMER, x) == g
    # The origin is the triangle's lower left vertex and (1,0,0)
    # its right one. L is the adjacent upper rectangle corner.
    H = (half, ss * x, ss * (1 - x * x).sqrt())
    L = (s(10) * y, -c(10) * y, (1 - y * y).sqrt())
    rectangle_upper = (c(10), s(10), REAL(0))
    z = (-L[0], L[1], L[2])
    along = sub(L, H)
    assert dot(L, H) == half and dot(along, z) == c(5)
    p = sub(z, scale(along, 2 * c(5)))
    assert all(dot(v, v) == 1 for v in (z, along, p, rectangle_upper))
    residual = dot(p, rectangle_upper)
    assert REAL.gt(residual, -REAL(167) / 1000) and REAL.lt(residual, -REAL(166) / 1000)
    assert [k for k in LABELS if angle(k) < 2 - angle(4) - angle(3) - angle(5)] == [3, 4]
    gamma_upper_cos = (3 * upper - 1) / 4
    # The upper face across the short edge of a Z must be a pentagon.
    assert REAL.lt(gamma_upper_cos, -ss)
    assert max(angular_sums(1)) == angle(30)
    assert REAL.gt(2 * (c(5) - gamma_upper_cos), 1)
    assert REAL.lt(gamma_upper_cos - c(5), c(6))
    assert max(angular_sums(2 - angle(6) - angle(5))) == angle(6)


def _monomers():
    """Exclude any ring containing (3,4,3).

    The basal cosine transfer decreases strictly on its domain. Pick
    the smaller basal dihedral at the two ends of this block. It does
    not exceed the symmetric angle. At that bound only the MD3 gap
    can be met and it requires equality. Both ends then force decagons
    meeting at the opposite corner of the middle rectangle.
    """
    half = REAL(1) / 2
    ss = s(3)
    e = half - (1 - c(10)).sqrt()
    fixed = (e - c(10) * half) / (s(10) * ss)
    pair = fixed, (1 - fixed * fixed).sqrt()
    assert quad_step(10, MONOMER, pair, True) == pair
    d_next = quad_step(10, DIMER, pair, True)
    assert d_next and quad_step(10, DIMER[::-1], d_next, True) == pair
    g, d = hinge(MONOMER, fixed), hinge(DIMER, fixed)
    assert g == e / ss and REAL.lt(g, 0) and REAL.lt(d, 0)
    u_cos, v_cos = -g, -d
    u_sin, v_sin = (1 - g * g).sqrt(), (1 - d * d).sqrt()
    # Bounds on the far gap cosine at the lower-angle end of a monomer.
    assert REAL.lt(ss * g, c(10))  # trapezoid
    assert REAL.lt(1 - 2 * ss * ss * g * g, c(5))  # triangle MM
    assert REAL.lt(ss / 2 * (1 - v_cos) + ss * u_sin * v_sin, half)  # triangle MD6
    md = -ss / 2 * u_cos * (1 + v_cos) + ss * u_sin * v_sin  # triangle MD3
    assert md == c(10)
    for label, value in ((3, md), (6, ss / 2 * u_cos * (1 - v_cos) + ss * u_sin * v_sin)):
        assert value == dot(triangle_ray(4, g, 1, True), triangle_ray(label, d, -1, True))
    assert max(angular_sums(2 - angle(3) - 2 * angle(4))) == angle(5)
    assert max(angular_sums(2 - angle(3) - angle(4) - angle(6))) == angle(3)
    assert max(angular_sums(2 - angle(4) - angle(6))) == angle(10)
    assert max(angular_sums(2 - 2 * angle(3) - angle(4))) == angle(10)
    assert angle(4) + 2 * angle(10) > 2
    lo, hi = quad_domain(10, DIMER)
    assert c(10) * half + s(10) * ss * lo == -ss  # cos(150 degrees)
    assert c(10) * half + s(10) * ss * hi == c(10)  # cos(144 degrees)


def menu(labels, folds):
    options = sector_menu(labels, folds)
    if options is None:
        return None
    return [p for p in options if p[0] in LABELS and p[2] in LABELS]


def tip_choices(station, hinges):
    labels, keys = station
    result = menu(labels, tuple(hinges[j] for j in keys))
    if result is None:
        return None
    choices = []
    for a, p, b, q, single in result:
        if single:
            ends = {(w[0], w[2]) for w in WORDS if w[1] == a}
        else:
            ends = product({x for x, y in ADJACENT if y == a}, {y for x, y in ADJACENT if x == b})
        choices.extend(Tip(l, a, p, b, q, r) for l, r in ends)
    return choices


def horizontal(hinge, label, fold, ceiling):
    # Follow the upper sector that is known from the preceding tip onto the
    # rectangle's top corner. The remaining side of the rectangle is horizontal.
    candidates = menu((4, 3, label), (hinge, fold))
    if candidates is None:
        return None
    return [(a, p, "one" if one else "two") for a, p, _, _, one in candidates if not p > ceiling]


def _edge_match(left, right):
    if left is None or right is None:
        return True
    # Two ends forcing a further 3 would give a triangular horizontal
    # panel. Its apex would require the two opposite slant rays to
    # coincide, but their horizontal projections are opposite, nonzero.
    return any(
        (p[0], q[0]) in ADJACENT
        and p[1].overlaps(q[1])
        and not (isinstance(p, K.FarTriangle) and isinstance(q, K.FarTriangle))
        for p in left
        for q in right
    )


def _possible(i, n):
    """Necessary closed walk of length five across rectangle top edges.

    Two corner triangles bound each T or Z. Thus all ascending edges
    have the same length, and all five rectangle tops the same height.
    The next facet cannot slope down, giving the fold bound -y. This
    argument concerns directions and works for arbitrary seed lengths.
    """
    first, last = Fraction(i, n), Fraction(i + 1, n)
    # The dimer transfer is monotone. Both unions enclose the whole interval.
    x, y = [a.union(b) for a, b in zip(_endpoint(first), _endpoint(last), strict=True)]
    u, v = spokes(10, DIMER, x, y)
    h = (v, u, u, v)
    ceiling = -y
    _, _, crown = K.obligations(h, words=WORDS, allowed=D.ALLOWED, adjacent=ADJACENT)
    stations = []
    # Apart from a sole upper C_n sector (at most 144°), only two sectors
    # (3,3), (3,4) or (3,5) fit at a base-T apex or base-Z top end above two T's.
    # Their sum cannot exceed 168°.
    min_cos = ball(c(30))
    for name, rim in K.STATIONS:
        gap = 1 - 2 * (arb(1) / 4 - 3 * h[1] / 4) ** 2 if name == "TTT" else (3 * h[1] - 1) / 4
        if gap < min_cos:
            continue
        if not all(crown(l, v, r) for l, v, r in zip(rim, rim[1:], rim[2:])):
            continue
        left = tip_choices(rim[1], h)
        right = left if name == "TTT" else tip_choices(rim[-2], h)
        if left is None or right is None:
            stations.append((None, None))
            continue
        if name == "TTT":
            matches = [(p, p) for p in left]
        else:
            matches = [
                (p, q)
                for p in left
                for q in right
                if p.right_sector == q.left_neighbor
                and p.right_neighbor == q.left_sector
                and p.right_fold.overlaps(q.left_fold)
            ]
        for p, q in matches:
            l = horizontal(h[0], p.left_neighbor, p.left_fold, ceiling)
            r = horizontal(h[3], q.right_neighbor, q.right_fold, ceiling)
            # Restrict the shared octagon test to the case in which
            # both further panels must begin with 3 or 6. A decagon
            # cannot occur in either position. The pentagon at the
            # short edge leaves the same gap bounds with 10 allowed.
            if (
                name == "TZT"
                and p.right_sector == 5
                and l
                and r
                and all(a in (3, 6) for a, _, _ in l + r)
            ):
                l, r = K.tztest(x, y, p, q, l, r, 10)
            if l != [] and r != []:
                stations.append((l, r))
    # Cyclic incidence of the five two-corner blocks. Deliberately allow
    # repeated stations and all mixtures of triangular/trapezoidal panels.
    edges = [{k for k, (b, _) in enumerate(stations) if _edge_match(a, b)} for _, a in stations]
    for i, one in enumerate(edges):
        reached = one
        for _ in range(4):
            reached = {j for k in reached for j in edges[k]}
        if i in reached:
            return True
    return False


def _dimers():
    lo, hi = LO, HI
    left, right = boundary_transfer(10, DIMER, lo), boundary_transfer(10, DIMER, hi)
    assert REAL.lt(lo, hi) and REAL.lt(hi, 0) and REAL.lt(right, left) and REAL.lt(left, 0)
    assert 4 * (1 - right**2) == 3 * (1 - hi**2)
    stack = [(j, 16) for j in range(16)]
    leaves = []
    while stack:
        i, n = stack.pop()
        if not _possible(i, n):
            leaves.append((i, n))
        elif n >= (1 << 22):
            raise ArithmeticError(f"Unresolved dimer interval [{i}/{n}, {i + 1}/{n}]")
        else:
            stack.extend(((2 * i, 2 * n), (2 * i + 1, 2 * n)))
    K.verify_partition(leaves)
    return dict(dimer_intervals=len(leaves), dimer_depth=max(n.bit_length() - 1 for i, n in leaves))


@cache
def continuous_check():
    """Verify the continuous-ring exclusions used in decagon.search."""
    if not __debug__:
        raise ValueError("Enable assertions for the decagon proof")
    with ctx.workprec(224):
        counts = Counter()
        for _, ring in D.census():
            if any(len(f) == 2 for f in ring):
                continue
            if set(ring) == {D.Q}:
                counts["uniform_belts"] += 1
                continue
            assert set(ring) <= {MONOMER, DIMER, DIMER[::-1]}
            for j, f in enumerate(ring):
                assert (f == DIMER) == (ring[(j + 1) % 10] == DIMER[::-1])
            counts["monomer_belts" if MONOMER in ring else "dimer_belts"] += 1
        _monomers()
        _all_dimer_middle()
        # Check the octagon subroutine's scope. The only new word is
        # the decagon. With a pentagonal cap its label cannot increase
        # any of the gap maxima used to test horizontal 3 and 6 edges.
        assert set(WORDS) - set(K.WORDS) == {D.C}
        for a in (3, 6):
            for b in (3, 6):
                for given in ((5, a), (5, 3, b), (a, b)):
                    gap = 2 - sum(map(angle, given))
                    full = max({0} | angular_sums(gap))
                    restricted = max({0} | angular_sums(gap, K.LABELS))
                    assert min(full, 1) == min(restricted, 1)
        return dict(counts, **_dimers(), **_uniform())


# Recovery of whole maps after the reduced-fan search.


def _subsets(t, at):
    """Return all cut sets leaving no face with exactly one acute tip.

    Each operation replaces a 3 by 66 at each affected corner. Thus the
    remaining number of 3's on a face is its original count minus the
    number of affected occurrences. Check a face when its last bit is
    assigned. The order only speeds up this exhaustive binary recursion.
    """
    rules = []
    for face in t.faces:
        acute = [t.vid[d] for d in face if t.label[d] == 3]
        if not acute:
            continue
        variables = tuple(at[v] for v in acute if v in at)
        forbidden = len(acute) - 1
        if forbidden > len(variables):
            continue
        if not variables:
            return
        rules.append((variables, forbidden))

    remaining = set(at.values())
    order = []
    while remaining:
        # Prefer tests with few undecided variables.
        score = Counter()
        for terms, _ in rules:
            free = remaining.intersection(terms)
            for x in free:
                score[x] += 8 ** (3 - len(free))
        x = min(remaining, key=lambda d: (-score[d], d))
        remaining.remove(x)
        order.append(x)
    index = {x: j for j, x in enumerate(order)}
    ending = [[] for _ in order]
    for terms, total in rules:
        ending[max(index[x] for x in terms)].append((terms, total))

    chosen = set()

    def visit(i):
        if i == len(order):
            yield frozenset(chosen)
            return
        x = order[i]
        for cut in (False, True):
            if cut:
                chosen.add(x)
            if all(sum(v in chosen for v in terms) != total for terms, total in ending[i]):
                yield from visit(i + 1)
        chosen.remove(x)

    yield from visit(0)


def _paired(b):
    """Choose independent shallow bevels, modulo all labelled map actions."""
    # This checks the strict uncut fan and all length equations, the
    # disjointness of the sites and the absence of other inverse moves.
    positive = D.certify(b)
    t = CoreTopology(b)
    edges = sites(b)
    ends = {t.vid[j]: d for d in edges for j in (d, t.twin[d])}
    group = [{d: ends[t.vid[g[d]]] for d in edges} for g in dart_actions(t)]

    # Independently count all orbits before requiring or excluding B.
    all_orbits, r = divmod(sum(1 << cycles(g)[1] for g in group), len(group))
    assert r == 0 and len(group) == positive["group"]
    seen, result = set(), set()
    for subset in _subsets(t, ends):
        if subset in seen:
            continue
        seen.update(frozenset(g[d] for d in subset) for g in group)
        result.add(insert_bevels(b, sorted(subset)))
    assert len(result) + positive["types"] == all_orbits
    return result


def _fan(t, folds, pending):
    """Complete a crown seam if trivalent and model folds leave a gap.

    For a crown on a three-triangle belt the seam dihedral is the sum
    of the rectangular wall and belt dihedrals. Use this only as a
    proposal. Check all common hinges and strict spherical links exactly.
    An unsuccessful proposal aborts the proof and never rejects a map.
    """

    def put(d, v):
        assert d not in folds or D.fold_cosine(folds[d]) == D.fold_cosine(v)
        folds[d] = folds[t.twin[d]] = v

    if pending:
        x, y = D.hinge(10, 4, 3), D.symmetric_fold()
        z = D.fold_id(x * y - ((1 - x * x) * (1 - y * y)).sqrt())
        for d, e in enumerate(t.twin):
            if t.label[d] == 4 and len(t.faces[t.fid[e]]) == 3:
                other = t.twin[t.follow[t.follow[d]]]
                if t.label[other] == 10:
                    put(d, z)
    while pending:
        previous, pending = pending, []
        for star in previous:
            for j in range(len(star)):
                loop = star[j:] + star[:j]
                start = loop[:-3]
                if all(d in folds for d in start):
                    values = D.complete(tuple(t.label[d] for d in loop), tuple(folds[d] for d in start))
                    for d, v in zip(loop, values, strict=True):
                        put(d, v)
                    break
            else:
                pending.append(star)
        if len(pending) >= len(previous):
            raise ValueError("Unresolved decagon link")
    assert len(folds) == len(t.label)


def _unpaired(b):
    """Restore diagonals and wheels. Try every support not producing a B."""
    assert not sites(b)
    result = set()
    for model in restore(b):
        t = CoreTopology(model)
        if not valid(t) or base(model) != b:
            continue
        positions = {
            s[0]: tuple(d for d in s if t.label[d] == 3) for s in t.stars if s[0] in t.optional
        }
        metric = phase.balance(*D.full(t))
        checked = False
        for subset in _subsets(t, {v: v for v in positions}):
            if not metric(subset):
                continue
            if not checked:
                _fan(t, *D.solve(t))
                checked = True
            q = unsaturate(model, [positions[v] for v in sorted(subset)]) if subset else model
            assert contract(q) == (model, len(subset))
            result.add(q)
    return result


def _develop(b):
    with ctx.workprec(192):
        return _paired(b) if D.pair(CoreTopology(b)) else _unpaired(b)


def _seeds(folder):
    single = load_maps(folder / "raw.json.gz")
    paired = load_maps(folder / "paired.json.gz")
    seat = tuple(range(10))
    isolated = polygons_code([(seat, D.C)] + D.crown(seat, 10))
    assert isolated in single
    for b in single | paired:
        t = CoreTopology(b)
        assert base(b) == b and max(t.label) == 10
        assert D.pair(t) == (b in paired)
    assert single.isdisjoint(paired)
    return sorted(chain(single, paired), key=lambda b: (-len(sites(b)), b))


def enumerate_maps(workers=1, *, ten_dir=None):
    """Return all unmarked C10 maps, including standard family members.

    If the caller is also generating pass B, ten_dir can point to its
    newly generated decagon stage. Otherwise regenerate the stage here.
    """
    if not __debug__ or workers < 1:
        raise ValueError("Enable assertions and supply a positive worker count")
    continuous_check()
    if ten_dir is None:
        with TemporaryDirectory() as folder:
            D.search(Path(folder), workers)
            seeds = _seeds(Path(folder))
    else:
        seeds = _seeds(Path(ten_dir))
    result = set()
    # Identical dart triples recur very frequently. Share their storage,
    # retaining every complete canonical code as the identity key.
    triples = {}
    with phase.pool(workers) as pool:
        for children in pool.imap_unordered(_develop, seeds):
            for child in children:
                code = tuple(triples.setdefault(row, row) for row in child)
                if code in result:
                    raise ValueError("Unmarked type assigned to two decagon parents")
                result.add(code)
    return result
