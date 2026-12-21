"""Isomorphisms of angular maps and the action on first-stage sites."""

from tiles import rings


def actions(c, target=None):
    """Isomorphisms from c to target, including reflections."""
    if target is None:
        target = c
    k, n, o = zip(*c)
    labels, nxt, opp = zip(*target)
    if len(k) != len(labels):
        return
    prev = {v: i for i, v in enumerate(nxt)}
    rev = [nxt[opp[prev[i]]] for i in range(len(nxt))]
    for a, b in ((nxt, opp), (prev, rev)):
        for start, label in enumerate(labels):
            if label != k[0]:
                continue
            p, queue = {0: start}, [0]
            for i in queue:
                j = p[i]
                links = [(n[i], a[j]), (o[i], b[j])]
                if k[i] != labels[j] or any(p.get(x, y) != y for x, y in links):
                    break
                for x, y in links:
                    if x not in p:
                        p[x] = y
                        queue.append(x)
            else:
                assert len(p) == len(c) == len(set(p.values()))
                yield p, a is prev


def bevel(c):
    k, n, o = zip(*c)
    site = [i for i, d in enumerate(o) if i < d and k[i] == k[d] == 10]
    pos = {d: i for i, a in enumerate(site) for d in (a, o[a])}
    verts = {d: h for h, f in enumerate(rings([n[a] for a in o])) for d in f}
    assert len({verts[d] for d in pos}) == len(pos)
    assert all(n[o[n[o[n[o[d]]]]]] == d and k[n[o[d]]] == 10 and k[n[o[n[d]]]] == 3 for d in pos)
    return site


def perms(c, site):
    _k, n, o = zip(*c)
    prev = {a: i for i, a in enumerate(n)}
    pos = {d: i for i, a in enumerate(site) for d in (a, o[a])}
    return sorted(
        {tuple(pos[prev[M[a]] if flip else M[a]] for a in site) for M, flip in actions(c)}
    )


def group_on_sites(code, openings, banks):
    if banks:
        return perms(code, banks)
    if not openings:
        return [[]]
    stars = list(rings([code[d][1] for _, _, d in code]))
    order = {d: j for j, i in enumerate(openings) for d in stars[i]}
    return sorted({tuple(order[g[stars[i][0]]] for i in openings) for g, _ in actions(code)})
