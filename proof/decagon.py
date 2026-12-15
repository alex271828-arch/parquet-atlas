"""Pass B on a decagon. Enumerate reduced fans, then count independent bevels.

The continuous-ring and crown lemmas are geometric inputs. Neither an earlier
catalogue nor a saved fold table is input. Every choice is tested on whole
angle words. Shared lengths are enforced in the inverse stages.
"""

from collections import Counter
from functools import cache
from multiprocessing import get_context
from pathlib import Path

from b_surface import (
    REAL,
    B,
    IncompatiblePanels,
    IntervalSurface,
    Invalid,
    T,
    Z,
    _frames,
    belt_symmetries,
    c,
    closed_rings,
    convex,
    dihedral_counts,
    dot,
    encode,
    extra_rays,
    first_disk,
    fold_id,
    known_rays,
    layer_spokes,
    link_fold,
    linked_assignments,
    menu,
    orbit,
    oriented_stars,
    outer_link,
    pivot,
    quad_domain,
    representatives,
    restricted_gap,
    s,
    transfer,
)
from b_surface import decode_fold as fold_cosine
from b_surface import fold_cosine as hinge
from flint import ctx
from reduction import (
    CoreTopology,
    dart_actions,
    dump_maps,
    fuse,
    polygons_code,
    summary,
    suppress,
    tips,
    wheels,
)
from reduction import sites as bevel_sites

C = (10,) * 10
N = 10
LABELS = (3, 4, 5, 6, 8, 10)
M, D, Q = (3, 4, 3), (3, 3, 4), (3, 3, 3)
FANS = oriented_stars(N, LABELS)


@cache
def window(fan):
    if len(fan) == 2:
        x = hinge(N, *fan)
        return x, x
    return quad_domain(N, fan)


def match(a, b):
    l, h = window(a[::-1])
    p, q = window(b)
    if l == h and p == q:
        return l == p
    return REAL.lt(l, q) and REAL.lt(p, h)


def advance(fan, x):
    l, h = window(fan)
    if len(fan) == 2:
        return window(fan[::-1])[0] if x == l else None
    if REAL.lt(l, x) and REAL.lt(x, h):
        return transfer(N, fan, x)
    return None


def check(ring, offset, initial):
    x = initial
    for j in range(N):
        x = advance(ring[(offset + j) % N], x)
        if x is None:
            return False
    return x == initial


def cyclic(ring):
    for i, fan in enumerate(ring):
        if len(fan) == 2:
            return check(ring, i, window(fan)[0])
    # An all-quadrivalent cycle is either entirely Q, or a cyclic tiling
    # by M and the pair D,reverse(D). M's symmetric input is in the strict
    # domain of D as well. Starting at a block boundary realizes any tiling.
    if ring[0] == Q:
        assert set(ring) == {Q}
        return check(ring, 0, REAL(0))
    assert set(ring) <= {M, D, D[::-1]}
    x = (REAL(1) / 2 - (1 - c(N)).sqrt() - c(N) / 2) / (s(N) * s(3))
    i = next(k for k, f in enumerate(ring) if f in (M, D))
    return check(ring, i, x)


def census():
    endpoint = {a: tuple(b for b in FANS if a[-1] == b[0] or {a[-1], b[0]} == {3, 6}) for a in FANS}
    local = {a: tuple(b for b in row if match(a, b)) for a, row in endpoint.items()}
    labelled = closed_rings(local, N)
    rows = representatives(labelled)
    assert len(rows) == dihedral_counts(local, N)["up_to_dihedral"]
    valid = [r for r in rows if cyclic(r)]
    return list(enumerate(valid, 1))


ALLOWED = frozenset(LABELS)
W = menu(N)

# The continuous dimer argument tests only triples of consecutive labels.
# Admitting B leaves exactly the same set of triples.
assert {w[:3] for w in W} == {w[:3] for w in W if sorted(w) != list(B)}


@cache
def allowed(labels, folds):
    return outer_link(labels, tuple(map(fold_cosine, folds))) and restricted_gap(labels, folds, ALLOWED)


def layers(ring):
    """Select whole panels on the ten sides and at each four-valent corner."""
    panels = tuple(
        tuple(w for w in W if w[:2] == (f[-1], ring[(i + 1) % N][0])) for i, f in enumerate(ring)
    )
    wedges = tuple(tuple(w for w in W if w[0] == f[1]) if len(f) == 3 else ((),) for f in ring)
    assert any(len(f) == 2 for f in ring)
    assert all(set(w) <= ALLOWED for domains in (panels, wedges) for ws in domains for w in ws)
    spokes = layer_spokes(C, ring)
    group = belt_symmetries(C, ring)

    def check_link(labels, cosines):
        return allowed(labels, tuple(map(fold_id, cosines)))

    results = {
        min(orbit(item, group)) for item in linked_assignments(ring, panels, wedges, spokes, check_link)
    }
    return sorted(results)


def frames(ring):
    j = next(k for k, p in enumerate(ring) if len(p) == 2)
    initial = window(ring[j])[0]
    x = initial
    hinges = [None] * N
    for k in range(N):
        i = (j + k) % N
        x = advance(ring[i], x)
        assert x is not None
        hinges[i] = fold_id(x)
    assert x == initial
    return _frames(ring, tuple(hinges), C)


def symmetric_fold():
    return -s(20) / ((1 - c(20)) * REAL(3).sqrt())


def anti(panel):
    fixed = symmetric_fold()
    frames = _frames((Q,) * N, (fold_id(fixed),) * N, C)
    assign = dict(edge_words=(panel,) * N, corner_words=(T,) * N)
    return encode(first_disk(assign, frames, C))


def starts(ring, assignments):
    """Instantiate directions for a ring with at least one trivalent corner."""
    if not assignments:
        return
    ff = frames(ring)
    for e, f in assignments:
        args = dict(edge_words=e, corner_words=f)
        try:
            yield IntervalSurface(encode(first_disk(args, ff, C)))
        except (Invalid, IncompatiblePanels):
            continue


def bad(s):
    """The current patch already contains a reducible pair, bevel or wheel."""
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


def reducing(t):
    return bool(wheels(CoreTopology(t))) or suppress(t) != t or fuse(t) != t


def explore(root, maximum):
    """Test every extension along a forced fold and retain reduced closed fans."""
    stack = [root.facets]
    seen = set()
    stats = Counter()
    free = []
    while stack:
        fs = stack.pop()
        stats["seen"] += 1
        try:
            s = root if fs is root.facets else IntervalSurface(fs)
        except Invalid:
            stats["invalid"] += 1
            continue
        if blocked(s) or bad(s) or (0 < maximum < 5 and most(s, maximum)):
            stats["early"] += 1
            continue
        if not s.starts:
            assert len(s.rays) - len(s.halfedges) // 2 + len(fs) == 2
            c = polygons_code([(f.ring, f.word) for f in fs])
            if reducing(c):
                stats["red"] += 1
            else:
                stats["closed"] += 1
                seen.add(c)
            continue
        v = pivot(s, False, words=W)
        if v is None:
            stats["free"] += 1
            free.append(fs)
            continue
        e, opts = v
        if not opts:
            stats["empty"] += 1
        stack.extend(s.advance(e, o) for o in opts)
    return seen, free, stats


def blocked(s):
    # At a rectangle with opposite 66 flanks and a D on either side,
    # the same trivalent D is forced at the other two ends (the
    # 144-degree gap can only be filled by D, or by two 3's which
    # do not span it). It would be removed by operation III.
    for f in s.facets:
        if f.word[0] != 4:
            continue
        tab = []
        for j, b in enumerate(f.ring):
            a = f.ring[j - 1]
            if (b, a) not in s.halfedges:
                tab.append(None)
                continue
            g = s.facets[s.halfedges[b, a][0]]
            x, y = g.word[g.ring.index(b)], g.word[g.ring.index(a)]
            tab.append(x if x == y else -1)
        if any(tab[j] == 10 and tab[j - 1] == tab[(j + 1) % 4] == 6 for j in range(4)):
            return True
    return False


def most(s, m):
    """There is a better D-D root in this partial map."""
    for f in s.facets[1:]:
        if f.word[0] != 10:
            continue
        pairs = sum(
            (b, f.ring[j - 1]) in s.halfedges
            and s.facets[s.halfedges[b, f.ring[j - 1]][0]].word[0] == 10
            for j, b in enumerate(f.ring)
        )
        if pairs > m:
            return True
    return False


def crown(base, first):
    new = tuple(range(first, first + 10))
    panels = [(new, C)]
    for k in range(0, 10, 2):
        j, h = (k + 1) % 10, (k + 2) % 10
        panels.append(((base[k], base[j], new[j], new[k]), Z))
        panels.append(((base[j], base[h], new[h], new[j]), (4,) * 4))
    return panels


def seat_allowed(kind):
    return kind in [{(3, 10)}, {(3, 3, 3)}, {(3, 4)}, {(4, 4)}, {(4, 5)}] or kind <= {
        (3, 5),
        (3, 6),
    }


def faces(t):
    return [(tuple(t.vid[d] for d in f), tuple(t.label[d] for d in f)) for f in t.faces]


def pair(t):
    return any(t.label[d] == t.label[e] == 10 for d, e in enumerate(t.twin))


def star(t):
    return {
        d: tuple(t.label[r] for r in s[s.index(d) + 1 :] + s[: s.index(d)]) for s in t.stars for d in s
    }


def cap(c):
    t = CoreTopology(c)
    fs = faces(t)
    st = star(t)
    for j, (v, w) in enumerate(fs):
        if w != C:
            continue
        kind = {tuple(sorted(st[d])) for d in t.faces[j]}
        if not seat_allowed(kind):
            continue
        for co in (v, v[1:] + v[:1]):
            child = polygons_code(fs[:j] + fs[j + 1 :] + crown(co, len(c)))
            yield child


def featured(t):
    """Every possible B necessarily has marking T22 or Q25."""
    if t.optional or tips(t):
        return False
    st = star(t)
    if any(st[d] in ((3, 3, 3), (4, 3, 4)) and t.label[d] == 3 for d in st):
        return False
    sites = {
        t.vid[d]
        for d, e in enumerate(t.twin)
        if t.label[d] == t.label[e] in (5, 8, 10)
        and sorted(st[d]) == [3, t.label[d]]
        and sorted(st[e]) == [3, t.label[d]]
    }
    for f in t.faces:
        if t.label[f[0]] not in (3, 6):
            continue
        for d in f:
            if t.label[d] != 3:
                continue
            if any(t.label[g] == 3 and t.vid[g] not in sites for g in f if g != d):
                continue
            if st[d] not in ((10, 10), (4, 5, 4)):
                return False
            if any(
                (t.label[g] == 6 and sorted(st[g]) != [4, 10])
                or (t.label[g] == 3 and st[g] != (10, 10))
                for g in f
                if g != d
            ):
                return False
    return True


def seat_phases(ring):
    """Necessary dihedral inequality at a seat of a Y^5 crown."""
    walls = [hinge(10, 3, 4), hinge(10, 4, 3)]
    if ring == (Q,) * 10:
        angles = [symmetric_fold()] * 10
    else:
        j = next(i for i, z in enumerate(ring) if len(z) == 2)
        x = window(ring[j])[0]
        angles = [None] * 10
        for k in range(10):
            i = (j + k) % 10
            x = advance(ring[i], x)
            angles[i] = x
        assert x == window(ring[j])[0]
    return [
        p for p in range(2) if all(REAL.gt(v + walls[(i + p) % 2], 0) for i, v in enumerate(angles))
    ]


def _search_ring(row):
    with ctx.workprec(192):
        i, ring = row
        stats = Counter()
        closed = set()
        # The dimer lemma excludes the M,D rings. The three-triangle lemma
        # forces one of two uniform choices at the symmetric fold.
        if set(ring) <= {M, D, D[::-1]}:
            return closed, dict(id=i, ring=ring, kind="continuous dimer exclusion")
        if set(ring) == {Q}:
            data = (IntervalSurface(anti(panel)) for panel in (T, Z))
            n = 2
        else:
            assignments = layers(ring)
            n = len(assignments)
            data = starts(ring, assignments)
        maximum = sum(10 in x for x in ring) // 2
        for start in data:
            stats["starts"] += 1
            seen, free, u = explore(start, maximum)
            stats.update(u)
            closed.update(seen)
            # Only an alternating open crown can use the seat lemma.
            for fs in free:
                assert fs == start.facets and len(fs) == 11
                assert set(ring) == {(4, 6), (6, 4)}
                assert Counter(tuple(sorted(g.word)) for g in fs) == Counter({C: 1, Z: 5, (4,) * 4: 5})
        phases = seat_phases(ring) if n else []
        if phases:
            assert seat_allowed({tuple(sorted(s)) for s in ring})
        return closed, dict(id=i, ring=ring, layers=n, stats=stats, closed=len(closed), seat=phases)


def search(out, workers=1):
    """Regenerate reduced decagon candidates. The common support test follows."""
    if not __debug__ or workers < 1:
        raise ValueError("Positive worker count and assertions required")
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    with ctx.workprec(192):
        rows = census()
        if workers > 1:
            # Give the rings with more adjacent decagons an early start.
            rows.sort(key=lambda row: -sum(10 in f for f in row[1]))
            with get_context("spawn").Pool(workers) as pool:
                results = pool.map(_search_ring, rows, chunksize=1)
        else:
            results = list(map(_search_ring, rows))
        direct = set.union(*(v for v, _ in results))
        summary(
            out / "walk.json",
            sorted((row for _, row in results), key=lambda row: row["id"]),
        )

    # In a base with adjacent decagons choose a root with the
    # most adjacent decagons. It cannot be the open crown.
    paired = {c for c in direct if pair(CoreTopology(c))}
    child = {z for c in direct - paired for z in cap(c)}
    other = {z for c in paired for z in cap(c)}
    assert all(pair(CoreTopology(c)) for c in other)
    raw = (direct | child) - paired
    assert all(not pair(CoreTopology(c)) and not bevel_sites(c) for c in raw)
    dump_maps(out / "paired.json.gz", paired)
    dump_maps(out / "angular.json.gz", direct)
    dump_maps(out / "raw.json.gz", raw)
    report = dict(
        direct=len(direct),
        paired=sum(pair(CoreTopology(c)) for c in direct),
        crowns=len(child),
        paired_children=len(other),
        union=len(direct | child),
        unpaired=len(raw),
    )

    summary(out / "summary.json", report)
    return report


# Geometric certification of every decagonal core and paired base.
@cache
def complete(w, x):
    rays = known_rays(w[: len(w) - 2], x)
    y = extra_rays(rays, dot(rays[0], rays[-1]), w[-2], w[-1])
    assert y is not None
    rays.append(y)
    assert len(w) == len(rays) and convex(rays)
    return tuple(link_fold(rays, w, (i + 1) % len(w)) for i in range(len(w)))


def solve(t):
    """Complete links with at most two missing sectors, requiring shared hinges."""
    angle = {}

    def put(d, v):
        assert d not in angle or fold_cosine(angle[d]) == fold_cosine(v)
        angle[d] = angle[t.twin[d]] = v

    for a in t.stars:
        if a[0] in t.optional:
            for d in a:
                put(d, fold_id(hinge(6, 5, 6)))
        if sorted(t.label[d] for d in a) == [3, 3, 3, 10]:
            q = next(d for d in a if t.label[d] == 10)
            put(q, fold_id(symmetric_fold()))
    # For a crown attached to a symmetric three-triangle belt,
    # the dihedral at the seam is the sum of the two cap angles.
    if all(
        len(a) == 5 or sorted(t.label[d] for d in a) in ([4, 6, 10], [5, 6, 6], [3, 3, 5, 5])
        for a in t.stars
    ):
        for d, e in enumerate(t.twin):
            if (
                t.label[d] == 4
                and len(t.faces[t.fid[e]]) == 3
                and len(next(a for a in t.stars if d in a)) == 5
            ):
                u, v = hinge(10, 4, 3), symmetric_fold()
                put(d, fold_id(u * v - ((1 - u * u) * (1 - v * v)).sqrt()))
    pending = t.stars
    while pending:
        old = pending
        pending = []
        for a in old:
            for i in range(len(a)):
                r = a[i:] + a[:i]
                q = r[: len(a) - 3]
                if all(d in angle for d in q):
                    values = complete(tuple(t.label[d] for d in r), tuple(angle[d] for d in q))
                    for d, v in zip(r, values):
                        put(d, v)
                    break
            else:
                pending.append(a)
        if len(pending) == len(old):
            break
    return angle, pending


def full(t):
    """Add the decagonal rows over the real quadratic field of the pentagon."""
    from b_inverse import matrix

    assert set(t.label) <= {3, 4, 5, 6, 10}
    cols, slots = matrix(t)
    if not t.pentagons:
        cols = [[[j for k in g[0] for j in (k, 0)], [j for k in g[0] for j in (0, k)]] for g in cols]
    old = {d: i for i, d in enumerate(d for d, g in enumerate(t.twin) if d < g)}
    # First two direction vectors form the coordinate basis. The
    # recurrence u_{i+2}=(1+tau) u_{i+1}-u_i uses tau^2=1-tau.
    for f in t.faces:
        if len(f) != 10:
            continue
        for j in (0, 1):
            i = len(cols[0][0])
            for g in cols:
                for col in g:
                    col.extend([0, 0])
            a, b, p, q = 1 - j, 0, j, 0
            for d in f:
                x, y = cols[old[min(d, t.twin[d])]]
                x[i], x[i + 1], y[i], y[i + 1] = a, b, b, a - b
                a, b, p, q = p, q, p + q - a, p - b
            assert (a, b, p, q) == (1 - j, 0, j, 0)
    return cols, slots


def possible(t, at):
    # A face retains exactly one 3. Is it at a decagon pair
    # (T22) or at a fixed 454 corner (Q25)?
    other = star(t)
    events = [[], []]
    for f in t.faces:
        if t.label[f[0]] not in (3, 6):
            continue
        acute = [d for d in f if t.label[d] == 3]
        if not acute:
            continue
        free = tuple(at[t.vid[d]] for d in acute if t.vid[d] in at)
        fixed = [d for d in acute if t.vid[d] not in at]
        if len(fixed) > 1:
            continue
        assert all(other[d] == (10, 10) for d in acute if t.vid[d] in at)
        assert all(other[d] == (4, 5, 4) for d in fixed)
        events[len(fixed)].append((free, len(acute) - 1))
    return events


def fixed_count(g, events):
    """Count invariant choices by subtracting those that produce no B."""
    from b_inverse import cycles

    bit, n = cycles(g)
    forbidden = [[] for _ in range(n)]
    live = [0] * (n + 1)
    for S, k in events:
        if k > len(S):
            continue
        if not S:
            return 1 << n
        fs = tuple(bit[d] for d in S)
        last = max(fs).bit_length() - 1
        forbidden[last].append((fs, k))
        for i in range(last + 1):
            for v in fs:
                live[i] |= v

    @cache
    def count(i, m):
        if i == n:
            return 1
        return sum(
            count(i + 1, mask & live[i + 1])
            for mask in (m, m | (1 << i))
            if all(sum(bool(mask & v) for v in fs) != k for fs, k in forbidden[i])
        )

    ans = (1 << n) - count(0, 0)
    count.cache_clear()
    return ans


def certify(c):
    """Check a paired base and apply Burnside to all legal sets of bevels."""
    from b_inverse import feasible

    t = CoreTopology(c)
    assert featured(t) and not reducing(c)
    sites = bevel_sites(c)
    assert sites and all(t.label[d] == 10 for d in sites)
    assert all(d in sites for d, e in enumerate(t.twin) if d < e and t.label[d] == t.label[e] == 10)
    assert not any(len(f) == 5 and t.label[f[0]] != 5 for f in t.faces)
    folds, pending = solve(t)
    assert not pending and len(folds) == len(c)
    cols, slots = full(t)
    assert not slots and feasible(cols, set(range(len(cols))), set())
    ends = {v: d for d in sites for v in (t.vid[d], t.vid[t.twin[d]])}
    assert len(ends) == 2 * len(sites)
    T, Q = possible(t, ends)
    ans = []
    for m in dart_actions(t):
        g = {d: ends[t.vid[m[d]]] for d in sites}
        assert set(g.values()) == set(sites)
        assert all(g[d] == ends[t.vid[m[t.twin[d]]]] for d in sites)
        ans.append(tuple(fixed_count(g, ev) for ev in (T, Q, T + Q)))
    sums = [sum(a) for a in zip(*ans)]
    n = len(ans)
    assert all(a % n == 0 for a in sums)
    tcount, qcount, total = [a // n for a in sums]
    assert total > 0
    return dict(
        fixed=sorted(ans),
        sites=len(sites),
        group=n,
        types=total,
        T22_only=total - qcount,
        Q25_only=total - tcount,
        both=tcount + qcount - total,
    )
