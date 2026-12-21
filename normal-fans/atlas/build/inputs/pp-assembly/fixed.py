import json
from collections import Counter
import balance

from tiles import rings


def actions(c):
    k, n, o = zip(*c)
    prev = {a: i for i, a in enumerate(n)}
    rev = [n[o[prev[d]]] for d in range(len(k))]
    for a, b in [(n, o), (prev, rev)]:
        for j, v in enumerate(k):
            if v != k[0]:
                continue
            M = {0: j}
            pending = [0]
            for d in pending:
                i = M[d]
                if k[i] != k[d]:
                    break
                if any(x in M and M[x] != y for x, y in ((n[d], a[i]), (o[d], b[i]))):
                    break
                for x, y in ((n[d], a[i]), (o[d], b[i])):
                    if x not in M:
                        M[x] = y
                        pending.append(x)
            else:
                assert len(set(M.values())) == len(k)
                yield M, a is prev


def bevel(c):
    k, n, o = zip(*c)
    site = [i for i, d in enumerate(o) if i < d and k[i] == k[d] == 10]
    pos = {d: i for i, a in enumerate(site) for d in (a, o[a])}
    verts = {d: h for h, f in enumerate(rings([n[a] for a in o])) for d in f}
    assert len({verts[d] for d in pos}) == len(pos)
    assert all(
        n[o[n[o[n[o[d]]]]]] == d and k[n[o[d]]] == 10 and k[n[o[n[d]]]] == 3
        for d in pos
    )
    return site


def perms(c, site):
    k, n, o = zip(*c)
    prev = {a: i for i, a in enumerate(n)}
    pos = {d: i for i, a in enumerate(site) for d in (a, o[a])}
    return sorted(
        {
            tuple(pos[prev[M[a]] if flip else M[a]] for a in site)
            for M, flip in actions(c)
        }
    )


def power(g):
    m = sum(1 << len(list(rings(v))) for v in g)
    assert m % len(g) == 0
    return m // len(g)


def compute():
    a = json.load(open("base.json"))
    B = []
    C = Counter()
    for i, (c, b) in enumerate(a):
        cert = balance.solve(c)
        assert balance.verify(c, cert)
        if cert["kind"] != "positive":
            C["unrealizable"] += 1
            B.append(None)
            assert not b
            continue
        if b:
            site = bevel(c)
            assert len(site) == b
            group = perms(c, site)
            m = power(group)
            C["bevel"] += 1
            C["types"] += m
            B.append(dict(types=m, group=group, sites=site))
        else:
            C["one choice"] += 1
            B.append(dict(types=1))
    print(C)
    json.dump(B, open("fixed.json", "w"), separators=(",", ":"))


if __name__ == "__main__":
    compute()
