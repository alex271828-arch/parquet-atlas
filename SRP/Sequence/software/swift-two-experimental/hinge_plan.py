"""Choose simultaneous closures using only the oriented unit-face map."""

from itertools import combinations
from collections import deque
import hinge_jacobian as jac
from hinge_jacobian import edge


def spans(graph, seeds):
    done = set()
    order = []
    cuts = list(map(len, graph))
    for a, b in seeds:
        cuts[a] -= 1
        cuts[b] -= 1
    queue = [v for v, d in enumerate(cuts) if d <= 3]
    for v in queue:
        done.add(v)
        order.append(v)
        for w in graph[v] - done:
            if edge(v, w) not in seeds:
                cuts[w] -= 1
                if cuts[w] == 3:
                    queue.append(w)
    return len(order) == len(graph)


def schedules(links, graph, edges, max_depth):
    """Search shared three-cut prefixes, in order of charged radicals."""
    levels = [deque() for _ in range(max_depth + 1)]
    for seeds in combinations(edges, 2):
        if not any(sum(v in e for e in seeds) == len(graph[v]) - 3 for e in seeds for v in e):
            continue
        if not spans(graph, seeds):
            continue
        g = list(graph)
        for a, b in seeds:
            g[a] = g[a] - {b}
            g[b] = g[b] - {a}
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
                ops = jac.op(links, v, known)
                step = 0 if jac.simple([arc for arc, e in ops]) else 1
                if cost + step <= max_depth:
                    levels[cost + step].append((seeds, g, seen, order + (v,), done | {v}))


def choose(links, edges):
    graph = [set(x) for x in links]
    if any(spans(graph, (e,)) for e in edges):
        raise ValueError("Expected minimum hinge count two")
    tried = set()
    for cost, seeds, order, pair in schedules(links, graph, edges, 9):
        plan = jac.plan(links, seeds, order, pair)
        if plan in tried:
            continue
        tried.add(plan)
        for mode in ("plain", "direct") if any(map(jac.simple, plan[1])) else ("plain",):
            if jac.passes(plan, 0, mode) and jac.passes(plan, 256, mode):
                return seeds, order, pair, cost, mode
    return None


def prepare(faces, limit):
    if any(len(f) not in (3, 4, 5) for f in faces):
        raise ValueError("Expected triangles, squares and pentagons")
    if 1 + max(map(max, faces)) > 63:
        raise ValueError("The signed cover supports at most 63 vertices")
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    links = jac.corners(faces)
    E = sorted({edge(v, w) for v, r in enumerate(links) for w in r})
    choice = choose(links, E)
    if choice is None:
        return None, E, None
    seeds, order, tests, cost, mode = choice
    plan = dict(seeds=seeds, prefix=order, tests=tests, radicals=cost, independence_test=mode)
    known = set(seeds)
    rank = {e: 0 for e in known}
    for i, v in enumerate(order):
        out = {edge(v, u) for u in links[v]} - known
        assert len(out) == 3
        for e in out:
            rank[e] = i + 1
        known |= out
    for e in tests:
        assert e not in known and all(len({edge(v, u) for u in links[v]} - known) == 3 for v in e)
    seq = [str(len(links)), str(len(E)), str(limit), *(str(E.index(e)) for e in seeds + tests)]
    for u, v in E:
        seq.extend(map(str, (u, v, rank.get((u, v), len(order) + 1))))
    for v, T in enumerate(links):
        a = min(T)
        ee = []
        s = ""
        for _ in T:
            ee.append(E.index(edge(v, a)))
            a, n = T[a]
            s += str(n)
        i = min(range(len(s)), key=lambda i: s[i:] + s[:i])
        seq.append(s[i:] + s[:i])
        seq.extend(map(str, ee[i:] + ee[:i]))
    return " ".join(seq) + "\n", E, plan
