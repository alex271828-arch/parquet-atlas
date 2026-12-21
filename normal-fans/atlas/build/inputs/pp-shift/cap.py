"""Stellations as a third site type, tested on the former reduced cores."""

from probe import *
from algebra import act, orbit, accepts, delete_redundant
from generate import equations, generators
from series import standard


def live(H, m):
    out = []
    for s in H.stars:
        a = [d for d in s if m >> H.id[d] & 1]
        if len(a) > 2:
            out.extend(a[-1:] + a[:-1])
    return out


def to_canonical(c, key):
    """Identify sectors by their terminal darts, allowing a reflection."""
    k, n, o = zip(*c)
    a, b, r = zip(*key)
    old = {u: i for i, u in enumerate(b)}
    for successor, twin in ((b, r), (old, [b[r[old[d]]] for d in range(len(a))])):
        for start, label in enumerate(a):
            if k[0] != label:
                continue
            p = {0: start}
            q = [0]
            for u in q:
                v = p[u]
                if k[u] != a[v]:
                    break
                links = [(n[u], successor[v]), (o[u], twin[v])]
                if any(s in p and p[s] != t for s, t in links):
                    break
                for s, t in links:
                    if s not in p:
                        p[s] = t
                        q.append(s)
            else:
                assert len(p) == len(c) == len(key)
                return p
    raise ValueError("Nonisomorphic angular maps")


def stars(H, allow=(3, 4, 5), guard="isolated"):
    """Only 5-stars can interfere with the original opening across a rim edge."""
    for s in H.stars:
        n = len(s)
        if n not in allow or not all(
            H.k[d] == n and H.word[H.cell[d]] == (n, 6, 6) for d in s
        ):
            continue
        if n == 5:
            adj = [H.cell[H.o[H.n[H.o[d]]]] for d in s]
            if guard == "isolated" and any(H.word[j] == (3,) * 5 for j in adj):
                continue
        yield "cap" + str(n), mask(H.id[d] for d in s)


def group_by_reduction(find):
    g = defaultdict(list)
    stats = Counter()
    for i, b in enumerate(B):
        if b["mode"] == "exceptional":
            continue
        H = chamber(Host(M[b["host"]].contract(b["constant"], False)))
        p = list(find(H))
        top = (1 << (len(H.o) // 2)) - 1
        assert union(v for _, v in p) == sum(v for _, v in p)
        code = H.contract(top ^ sum(v for _, v in p))
        if p:
            assert not list(find(chamber(Host(code))))
        stats.update(k for k, m in p)
        g[code].append((i, p))
    print(
        "New count", len(g) + 155, "ordinary", len(g), "occurrences", stats, flush=True
    )
    return g


def lift(i, p, key):
    b = B[i]
    h = M[b["host"]]
    u = b["constant"]
    c = h.contract(u, False)
    H = Host(c)
    idx = live(h, u)
    fine = [h.path(idx[d], idx[r]) for d, r in enumerate(H.o) if d < r]
    assert sum(fine) == u == union(fine)
    bits = [union(fine[d] for d in bit_indices(m)) for kind, m in p]
    base = u ^ sum(bits)
    raw = h.contract(base, False)
    f = to_canonical(raw, key)
    address = {}
    for d, x in enumerate(live(h, base)):
        if raw[d][0] == 3:
            y = h.turn(x, -120)
            if y != None:
                address[y] = f[d]
    extras = bits + b["bits"]
    tags = [k for k, m in p] + [b["mode"]] * len(b["bits"])
    ports = {}
    for tag, r in zip(tags, extras):
        q = tuple(sorted(j for x, j in address.items() if r >> h.id[x] & 1))
        assert len(q) == (int(tag[-1]) if tag.startswith("cap") else 2), (
            i,
            tag,
            q,
            b["mode"],
        )
        assert q not in ports
        ports[q] = r
    return i, base, ports, len(bits), tags


def unions(gen):
    s = set()
    for m in gen:
        s.update([m | q for q in s])
        s.add(m)
    return s


def image(q, g):
    return tuple(sorted(g[i] for i in q))


def classify(a, items):
    routes = [lift(i, p, a) for i, p in items]
    maps = [p for p, r in actions(a)]
    s = {image(q, m) for i, b, w, n, t in routes for q in w for m in maps}
    i, base, ports, n, tags = max(routes, key=lambda t: len(t[2]))
    if set(ports) != s:
        return None, "top"
    keys = list(ports)
    group = sorted({tuple(keys.index(image(q, m)) for q in keys) for m in maps})
    expected = set()
    total = 0
    for j, f, w, k, t in routes:
        loc = [keys.index(q) for q in w]
        for b in unions(B[j]["gen"]):
            val = act((b << k) | ((1 << k) - 1), loc)
            expected.update(orbit(val, group))
        total += int(T[j]["types"])
    if (1 << len(s)) - 1 not in expected:
        return None, "topmask"
    gen = delete_redundant(expected)
    if unions(gen) != expected:
        return None, "closure"
    if total != sum(min(orbit(v, group)) == v for v in expected):
        return None, "symmetry"
    return dict(
        host=B[i]["host"],
        constant=base,
        bits=list(ports.values()),
        kinds=tags,
        gen=gen,
        group=group,
        original=[B[j]["core"] for j, k in items],
        count=total,
        placed=len(expected),
    ), None
