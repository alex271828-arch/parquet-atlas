"""Cover exceptional mixed facets by cuts, prisms and three constructions.

Use Pryakhin's planar dictionary, strict spherical links, the parallel cut
below and the equilibrium criterion for refinement. See README.md. A collar lists
consecutive sector labels at each corner of the marked facet.
No input catalogue, global label bound, or mixed-facet classification.
"""

from pathlib import Path
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from flint import arb, ctx
import argparse, json
from lib import disks, fans
from lib.spherical import (
    planar_words,
    panels,
    angle,
    states,
    trig_ball,
    tri_cos,
    quad_constraints,
    quad_domain,
    REAL,
    turn,
    middle,
    halves,
    rim_test,
)

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

letters = planar_words()
blocks = ((1, 2, 3, 4, 5), (6, 7, 8, 9, 10, 11, 12, 14, 15, 16), (13,))
limit = 60


@cache
def central_states(f):
    return tuple(states(f, limit))


@cache
def affine(f, c):
    return quad_constraints(f, c, trig_ball)


@cache
def domain(f, c):
    """Enclose the possible cosine between f and c[0]."""
    if len(c) == 2:
        return (tri_cos(f, *c, False),) * 2
    lo, hi = arb(-1), arb(1)
    if len(c) == 3:
        for a, b in affine(f, c):
            if b > 0:
                lo = lo.max(-a / b)
            if b < 0:
                hi = hi.min(-a / b)
    return lo, hi


def cutoff():
    # For j > 60 the other sectors sum to within pi/30 of pi.
    # Thus only 36j, 44j and 333j fit. Their low-low cosines are
    # at most -cos(2pi/j) or (1-4cos(2pi/j))/3 by the link inequalities.
    assert angle(3) + angle(5) < angle(60)
    assert min(angle(3) + angle(7), angle(4) + angle(5), 2 * angle(3) + angle(4)) > 2 - angle(60)
    x = trig_ball(60)[0]
    assert 100 * x < -99 and 100 * (1 + 4 * x) < -297
    high = (12, 30)
    for f in high:
        assert angle(f) + angle(60) + angle(3) > 2
        for c in central_states(f):
            a, b = domain(f, c)
            assert 100 * a > -95 and 100 * b < 95
    for w in letters[:16]:
        for i, f in enumerate(w):
            if f == 3:  # opposite j in 333j
                assert w[i - 1] in high
            if f in (3, 4, 6) and w[(i + 1) % len(w)] in (3, 4, 6):  # radial j
                assert f in (4, 6) and w[(i + 1) % len(w)] == f and w[i - 1] in high


@cache
def common(f, c, g, d):
    """Read both sectors from the common edge. Resolve open endpoints exactly."""
    if len(c) == 3 and len(d) == 2:
        return common(g, d, f, c)
    lo, hi = domain(f, c)
    a, b = domain(g, d)
    if hi < a or b < lo:
        return
    if len(c) == 2 and len(d) == 3 and not (a < lo and hi < b):
        y = tri_cos(f, *c, True)
        left, right = quad_domain(g, d)
        if not (REAL.lt(left, y) and REAL.lt(y, right)):
            return
    return lo.max(a).union(hi.min(b))


def cycles(w, neighbors):
    """List compatible circuits and keep one per symmetry of the base."""
    edges = []
    for f, g in zip(w, w[1:] + w[:1]):
        row = defaultdict(dict)
        for c, d in product(central_states(f), central_states(g)):
            if d[0] in neighbors[c[-1]]:
                x = common(f, c[::-1], g, d)
                if x is not None:
                    row[c][d] = x
        edges.append(row)
    n = len(w)
    start = min(range(n), key=lambda i: len(edges[i]))

    def first(c):
        for a, b in [(w, c), (w[::-1], tuple(s[::-1] for s in c[::-1]))]:
            for i in range(n):
                if a[i:] + a[:i] == w and b[i:] + b[:i] < c:
                    return False
        return True

    def extend(i, path):
        if len(path) == n:
            c = path[-start:] + path[:-start]
            if path[0] in edges[i].get(path[-1], ()) and first(c):
                yield c, [edges[j][c[j]][c[(j + 1) % n]] for j in range(n)]
            return
        for d in edges[i].get(path[-1], ()):
            yield from extend((i + 1) % n, path + (d,))

    for root in edges[start]:
        yield from extend(start, (root,))


def transfer(f, c, x):
    y = turn(f, c, x)
    if y is None or x.rad() < 1e-15:
        return y

    # The adjacent cosine decreases. Use a true endpoint only if strict.
    def bound(z, fallback):
        if all(a + b * z > 0 for a, b in affine(f, c)):
            return turn(f, c, z)
        return fallback

    lo, hi = domain(f, c[::-1])
    span = bound(x.upper(), lo).union(bound(x.lower(), hi))
    if y.overlaps(span):
        return y.intersection(span)


def narrow(w, c, t, initial=False):
    """Propagate along quadrilaterals both ways, then check all spokes."""
    t = list(t)
    step = turn if initial else transfer
    indices = range(len(w))
    for _ in range(2 if initial else 1):
        for direction in (1, -1):
            for i in indices[::direction]:
                if len(c[i]) != 3:
                    continue
                a, b = (i - 1, i) if direction == 1 else (i, i - 1)
                y = step(w[i], c[i][::direction], t[a])
                if y is None or not y.overlaps(t[b]):
                    return
                t[b] = t[b].intersection(y)
    q = [middle(w[i], c[i], t[i - 1], t[i]) for i in indices]
    if None not in q:
        return t, q


def projected(w, c, t, rim, stats):
    """For consecutive pentagons, project the opposite arc onto one fold."""
    n = len(w)
    j = next(i for i in range(n) if len(c[i]) == len(c[(i + 1) % n]) == 4)
    arc = [(j + i) % n for i in range(2, n)]
    k = arc[(len(arc) + 1) // 2]

    def restrict(u, i, x):
        if u[i].overlaps(x):
            v = u[:]
            v[i] = u[i].intersection(x)
            return narrow(w, c, v)

    def radial(a, b, h):
        r = restrict(t, k, (arb(a) / 2**h).union(arb(b) / 2**h))
        if r:
            r = narrow(w, c, r[0])
        if r and rim([c[i] for i in arc], [r[1][i] for i in arc], False):
            return r[0]

    cells = [-1, 0]
    for h in range(29):
        stats["project"] += len(cells)
        cells = [i for i in cells if radial(i, i + 1, h)]
        if h < 28:
            cells = [j for i in cells for j in (2 * i, 2 * i + 1)]
    parts = []
    for i in cells:
        if parts and parts[-1][1] == i:
            parts[-1][1] += 1
        else:
            parts.append([i, i + 1])
    stats["blocks"] += len(parts)

    def last(u, x, depth):
        stats["last"] += 1
        r = restrict(u, j, 2 * x * x - 1)
        if r and rim(c, r[1]):
            if depth == 26:
                raise ArithmeticError(("unresolved", w, c))
            for y in halves(x):
                last(u, y, depth + 1)

    for a, b in parts:
        u = radial(a, b, 28)
        if u:
            last(u, arb(0).union(arb(1)), 0)


def compute(index, book):
    """Keep anchored collars. Every remaining interval must be excluded."""
    w = letters[index - 1]
    neighbors, rim = rim_test(book)
    stats = Counter()
    keep = []

    def live(c, t, budget, depth=0):
        stats["boxes"] += 1
        r = narrow(w, c, t)
        if not r:
            return False
        t, q = r
        k = max(range(len(w)), key=lambda i: float(t[i].rad()))
        small = t[k].rad() < 1e-12
        if (small or depth >= 4) and not rim(c, q):
            return False
        if small or depth >= budget:
            return True
        return any(live(c, t[:k] + [x] + t[k + 1 :], budget, depth + 1) for x in halves(t[k]))

    for c, t in cycles(w, neighbors):
        stats["cycles"] += 1
        r = narrow(w, c, t, initial=True)
        if not r:
            continue
        stats["initial"] += 1
        if not live(c, r[0], 22):
            continue
        if min(map(len, c)) == 2 and max(map(len, c)) <= 3:
            keep.append(c)
        elif sum(len(s) == 4 for s in c) == 2:
            projected(w, c, r[0], rim, stats)
        elif live(c, r[0], 58):
            raise ArithmeticError(("unresolved", w, c))
    return dict(base=w, collars=sorted(keep), counts=dict(stats))


def cut(word, collar, metric):
    """At each 6 a parallel cut splits the turn symmetrically into two 30s."""
    return set(word) == {6, 12} and all(
        (f == 6 and u == (3, 3, 3) and z[0] == z[-1]) or (f == 12 and u in ((3, 6), (6, 3)))
        for f, u, z in zip(word, collar, metric)
    )


def search():
    cutoff()
    # A small parallel cut changes a point contact from 3 to 66.
    # This cannot turn an ordinary panel into an exceptional one.
    ordinary = set(panels(letters[16:], 6))
    for w in ordinary:
        for i, f in enumerate(w):
            if f == 3:
                assert w[:i] + (6, 6) + w[i + 1 :] in ordinary
    assert sorted(i for group in blocks for i in group) == list(range(1, 17))
    roots, maps, stats = {}, set(), Counter()
    for rank, group in enumerate(blocks):
        # A fan need only be covered in its first applicable group.
        ids = [i for block in blocks[rank:] for i in block] + [17, 18, 19]
        book = panels([letters[i - 1] for i in ids], limit)
        disks.setup(book)
        for i in group:
            r = roots[i] = compute(i, book)
            stats.update(r["counts"])
            stats["rigid"] += len(r["collars"])
            r["closures"] = []
            for c in r["collars"]:
                d = disks.Search()
                d.root(r["base"], c, cut)
                for u in d.closed:
                    assert all(w in disks.full for w in fans.nodes(u))
                r["closures"].append((d.stats, sorted(d.closed)))
                stats.update(d.stats)
                maps.update(d.closed)
            print(i, r["counts"]["cycles"], "cycles,", len(r["collars"]), "rigid", flush=True)
    print(dict(stats), len(maps), "distinct completions", flush=True)
    return roots, sorted(maps)


def run(path):
    with ctx.workprec(156):
        roots, maps = search()
        winners, placements = fans.compare(maps, prism_orders=(12, 30))
        # Identify the survivors only after comparison and prove existence.
        models = fans.certified_models("mixed-")
        assert set(winners) == set(models.values())
        ids = {u: i for i, u in enumerate(maps)}
        for r in roots.values():
            r["closures"] = [(s, [ids[u] for u in v]) for s, v in r["closures"]]
        proof = dict(
            roots=roots, maps=maps, placements=placements, survivors={k: ids[u] for k, u in models.items()}
        )
        path.write_text(json.dumps(proof, separators=(",", ":")) + "\n")
        print(len(placements), "strict refinements. Retained", *models, flush=True)
        return models


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=Path("mixed.json"))
    run(parser.parse_args().output)
