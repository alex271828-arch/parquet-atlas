"""Prepare the propagation order and two-seed independence tests.

A one-seed search uses the marked edge. A three-seed search starts at
a triangular face. In both cases automorphisms reduce the first fold.
For two seeds we seek a pair of independent closures after a common
sequence of vertex steps. These tests select a plan. Every exclusion
is proved separately by the signed cover.
"""

from collections import deque
from functools import lru_cache
from itertools import combinations, permutations

from flint import acb, arb, ctx

from .hinges import Unresolved


def prepare(surface, k, single, limit):
    """Assign edge priorities and encode each cyclic link for the native cover."""
    if surface.n > 63 or any(len(f) not in (3, 4, 5) for f in surface.faces):
        raise Unresolved("Signed covers support at most 63 vertices and face sizes 3, 4, 5")
    links = surface.corners
    minimum = 3 if k == 1 else 4
    if any(not minimum <= len(link) <= 5 for link in links):
        raise Unresolved("Unsupported degree or angle sum at vertex")
    edges = sorted(surface.edges)
    index = {e: i for i, e in enumerate(edges)}
    data = [len(links), len(edges), limit]
    representatives = []
    if k == 2:
        choice = _two_seed_plan(links, edges)
        if choice is None:
            return None
        plan, ranks = choice
        data.extend(index[e] for e in plan["seeds"] + plan["tests"])
    else:
        plan, ranks, orbits = _orbit_plan(surface, links, edges, single)
        orbit = plan["first_edge_orbit"]
        data.extend(index[e] for e in plan["seeds"])
        data.append(len(orbit))
        data.extend(index[e] for e in orbit)
        representatives = [index[orbits[e][0]] for e in edges]

    for u, v in edges:
        data.extend((u, v, ranks[u, v]))
    for v, link in enumerate(links):
        # The same canonical rotation of the word and incident edge indices
        # permits sharing an interval table between equal vertex figures.
        a = min(link)
        indices, word = [], ""
        for _ in link:
            indices.append(index[edge(v, a)])
            a, n = link[a]
            word += str(n)
        i = min(range(len(link)), key=lambda i: word[i:] + word[:i])
        data.append(word[i:] + word[:i])
        data.extend(indices[i:] + indices[:i])
    data.extend(representatives)
    return " ".join(map(str, data)) + "\n", edges, plan


def _orbit_plan(surface, links, edges, single):
    """At k=1 or 3 use the orbit of the first seed to fix its sign and rank."""
    faces = surface.faces
    actions = [p for _, p in surface.automorphisms]
    orbits = {(u, v): sorted({edge(p[u], p[v]) for p in actions}) for u, v in edges}
    if single is not None:
        triangle = None
        seeds = (edge(*single),)
    else:
        if not all(len(link) == 5 for link in links):
            raise Unresolved("Three seeds require degree five at every vertex")
        if not any(len(face) == 3 for face in faces):
            raise Unresolved("The three-seed plan requires a triangle")
        # Prefer large edge orbits, then squares, pentagons and triangle-only stars.
        priority = {3: 0, 4: 2, 5: 1}
        weights = [priority[max(n for _, n in link.values())] for link in links]

        def score(uvw):
            u, v, _ = uvw
            return (
                -len(orbits[edge(u, v)]),
                -sum(weights[i] for i in uvw),
                -weights[u],
                -weights[v],
                uvw,
            )

        triangle = min(
            (t for face in faces if len(face) == 3 for t in permutations(face)), key=score
        )
        u, v, w = triangle
        seeds = (edge(u, v), edge(u, w), edge(v, w))
    ranks, layers = _propagate(links, seeds)
    return (
        dict(
            triangle=triangle,
            seeds=seeds,
            propagation=layers,
            automorphisms=len(actions),
            first_edge_orbit=orbits[seeds[0]],
            first_fold_nonnegative=True,
            edge_orbits=len({orbit[0] for orbit in orbits.values()}),
        ),
        ranks,
        orbits,
    )


def _propagate(links, seeds):
    ranks = {e: 0 for e in seeds}
    remaining = set(range(len(links)))
    stars = [{edge(v, w) for w in link} for v, link in enumerate(links)]
    layers = []
    while remaining:
        ready = sorted(v for v in remaining if len(stars[v] - ranks.keys()) <= 3)
        if not ready:
            raise Unresolved("Initial hinges do not span the map")
        for v in ready:
            remaining.remove(v)
            for e in stars[v] - ranks.keys():
                ranks[e] = len(layers) + 1
        layers.append(ready)
    return ranks, layers


def _two_seed_plan(links, edges):
    """Find two independent tests on the same three-cut prefix."""
    graph = [set(x) for x in links]
    tried = set()
    for cost, seeds, order, tests in _schedules(links, graph, edges, 9):
        operations = _operations(links, seeds, order, tests)
        if operations in tried:
            continue
        tried.add(operations)
        for mode in ("plain", "direct") if any(map(_simple, operations[1])) else ("plain",):
            if _independent(operations, 0, mode) and _independent(operations, 256, mode):
                plan = dict(
                    seeds=seeds, prefix=order, tests=tests, radicals=cost, independence_test=mode
                )
                ranks = {e: 0 for e in seeds}
                for i, v in enumerate(order, 1):
                    out = {edge(v, u) for u in links[v]} - ranks.keys()
                    assert len(out) == 3
                    ranks.update(dict.fromkeys(out, i))
                for e in tests:
                    assert e not in ranks
                    assert all(len({edge(v, u) for u in links[v]} - ranks.keys()) == 3 for v in e)
                return plan, {e: ranks.get(e, len(order) + 1) for e in edges}
    return None


def _spans(unknown):
    """Check propagation from this specific pair of seeds.

    The marking already established that two is the minimum. Here each
    graph edge represents a hinge still unknown after both seeds are fixed.
    """
    degree = list(map(len, unknown))
    queue = [v for v, d in enumerate(degree) if d <= 3]
    for v in queue:
        for w in unknown[v]:
            degree[w] -= 1
            if degree[w] == 3:
                queue.append(w)
    return len(queue) == len(unknown)


def _schedules(links, graph, edges, max_depth):
    """Search shared three-cut prefixes, in order of charged radicals."""
    levels = [deque() for _ in range(max_depth + 1)]
    for seeds in combinations(edges, 2):
        if not any(sum(v in e for e in seeds) == len(graph[v]) - 3 for e in seeds for v in e):
            continue
        g = list(graph)
        for a, b in seeds:
            g[a] = g[a] - {b}
            g[b] = g[b] - {a}
        if _spans(g):
            levels[0].append((seeds, g, set(), (), frozenset()))
    for cost, queue in enumerate(levels):
        while queue:
            seeds, g, seen, order, done = queue.popleft()
            if done in seen:
                continue
            seen.add(done)
            ready = {i for i, r in enumerate(g) if i not in done and len(r - done) == 3}
            choices = sorted((a, b) for a in ready for b in g[a] & ready if a < b)
            for p, q in combinations(choices, 2):
                active = set(p + q)
                for v in reversed(order):
                    if not (g[v] & active):
                        break
                    active.add(v)
                else:
                    if all(a in active or b in active for a, b in seeds):
                        yield cost, seeds, order, (p, q)
            if len(order) >= 12:
                continue
            for v in sorted(ready):
                if done | {v} in seen:
                    continue
                known = {edge(v, u): 0 for u in graph[v] - (g[v] - done)}
                ops = _arcs(links, v, known)
                step = 0 if _simple([arc for arc, _ in ops]) else 1
                if cost + step <= max_depth:
                    levels[cost + step].append((seeds, g, seen, order + (v,), done | {v}))


# A three-cut step partitions the link into three arcs of known folds.
# The two endpoint equations of each test hinge share that hinge.


def edge(a, b):
    return min(a, b), max(a, b)


def _arcs(links, v, known):
    link = links[v]
    t = min(a for a in link if edge(v, a) not in known)
    begin = t
    arcs = []
    for _ in range(3):
        t, n = link[t]
        part = [n]
        while edge(v, t) in known:
            part.append(known[edge(v, t)])
            t, n = link[t]
            part.append(n)
        arcs.append((tuple(part), edge(v, t)))
    assert t == begin and len(set(e for p, e in arcs)) == 3
    return arcs


def _simple(parts):
    a, b, c = sorted(parts, key=len)
    return len(b) == 1 and len(c) == 3 and sorted([a[0], b[0]]) == sorted([c[0], c[2]])


def _operations(links, seeds, order, pairs):
    known = {e: i for i, e in enumerate(seeds)}
    steps = []
    for v in order:
        arcs = _arcs(links, v, known)
        for p, e in arcs:
            known[e] = len(known)
        steps.append(tuple(p for p, e in arcs))
    end = []
    for pair in pairs:
        for v in pair:
            arcs = _arcs(links, v, known)
            j = next(i for i, (p, e) in enumerate(arcs) if e == pair)
            end.append(tuple(p for p, e in arcs[j:] + arcs[:j]))
    return tuple(steps), tuple(end)


# Test the Jacobian of the two closure equations on all formal sign
# branches. Complex arithmetic screens proposals before a 256-bit check.


class Jet:
    """A complex value and its derivatives in both seed parameters."""

    __slots__ = "a", "x", "y"

    def __init__(t, a, x=0, y=0):
        t.a, t.x, t.y = a, x, y

    def __add__(p, q):
        return Jet(p.a + q.a, p.x + q.x, p.y + q.y)

    def __sub__(p, q):
        return Jet(p.a - q.a, p.x - q.x, p.y - q.y)

    def __neg__(p):
        return Jet(-p.a, -p.x, -p.y)

    def __mul__(p, q):
        return Jet(p.a * q.a, p.x * q.a + p.a * q.x, p.y * q.a + p.a * q.y)

    def inv(p):
        v = 1 / p.a
        g = -v * v
        return Jet(v, g * p.x, g * p.y)

    def sqrt(p):
        z = p.a
        v = (acb(0, 1) * (-z).sqrt() if z.real < 0 else z.sqrt()) if type(z) == acb else z**0.5
        g = 1 / (v + v)
        return Jet(v, g * p.x, g * p.y)


def wedge(p, q):
    return p.x * q.y - p.y * q.x


def sq(x):
    return x * x


@lru_cache(None)
def sectors(bits):
    result = {}
    for n in [3, 4, 5]:
        a = arb.pi() * (n - 2) / n
        if bits:
            result[n] = Jet(acb(a.cos())), Jet(acb(a.sin()))
        else:
            result[n] = Jet(complex(float(a.cos()))), Jet(complex(float(a.sin())))
    return result


def arc(p, X, S):
    # First column and remaining first-row entries of a rotation.
    c, s = S[p[0]]
    zero = Jet(c.a * 0)
    if len(p) == 1:
        return c, s, zero, -s, zero
    x, y = X[p[1]]
    b, t = S[p[2]]
    l = c * b - s * x * t
    m = s * b + c * x * t
    n = y * t
    r = -c * t - s * x * b
    w = s * y
    if len(p) == 3:
        return l, m, n, r, w
    assert len(p) == 5
    x2, y2 = X[p[3]]
    d, u = S[p[4]]
    j = r * x2 + w * y2
    return (
        l * d + j * u,
        m * d + ((-s * t + c * x * b) * x2 - c * y * y2) * u,
        n * d + (y * b * x2 + x * y2) * u,
        -l * u + j * d,
        -r * y2 + w * x2,
    )


def row(A, B, C):
    return (A[3] * B[1] + A[4] * B[2], A[4] * B[1] - A[3] * B[2], C[0] - A[0] * B[0])


def joint(U, V):
    a, b, r = U
    c, d, s = V
    return sq(r * d - b * s) + sq(a * s - r * c) - sq(a * d - b * c)


def close(U, V, L, M, X, S, mode):
    if mode == "plain" or not (_simple(L) or _simple(M)):
        return joint(U, V)
    if not _simple(L):
        return close(V, U, M, L, X, S, mode)
    a, b, r = U
    c, d, s = V
    p = next(t for t in L if len(t) == 3)
    tau = S[p[0]][1] * S[p[2]][1] * X[p[1]][1]
    return c * (a * r + b * tau) + d * (b * r - a * tau) - s * (a * a + b * b)


def chart(t):
    w = Jet(1)
    h = (w + t * t).inv()
    return (w - t * t) * h, (t + t) * h


def evaluate(P, seedvals, good, S, mode):
    steps, end = P

    def solve(i, X):
        if i == len(steps):
            U, V, W, T = (row(*(arc(p, X, S) for p in parts)) for parts in end)
            f = close(U, V, end[0], end[1], X, S, mode)
            g = close(W, T, end[2], end[3], X, S, mode)
            if not (good(f.a) and good(g.a) and good(wedge(f, g))):
                return
            return f, g
        arcs = [arc(p, X, S) for p in steps[i]]
        rows = [row(arcs[j], arcs[(j + 1) % 3], arcs[(j + 2) % 3]) for j in range(3)]
        out = []
        free = _simple(steps[i])
        for a, b, r in rows:
            d = a * a + b * b
            if not good(d.a):
                return
            if not out:
                h = d - r * r
                if not good(h.a):
                    return
                if free:
                    p = next(p for p in steps[i] if len(p) == 3)
                    tau = S[p[0]][1] * S[p[2]][1] * X[p[1]][1]
                else:
                    tau = h.sqrt()
            D = d.inv()
            out.append((a * r * D, b * r * D, b * tau * D, a * tau * D))
        left = solve(i + 1, X + [(l + p, m - q) for l, m, p, q in out])
        if not left or free:
            return left
        right = solve(i + 1, X + [(l - p, m + q) for l, m, p, q in out])
        if not right:
            return
        return left[0] * right[0], left[1] * right[1]

    return solve(0, seedvals)


def _independent(P, bits, mode):
    with ctx.workprec(bits or 64):
        T = acb if bits else complex
        good = (lambda a: a.is_finite() and 0 not in a) if bits else (lambda a: abs(a) > 1e-13)
        values = [chart(Jet(T(1) / 3, 1, 0)), chart(Jet(T(2) / 7, 0, 1))]
        ans = evaluate(P, values, good, sectors(bits), mode)
        return bool(ans and (not bits or good(wedge(*ans))))
