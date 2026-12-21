"""Walk straight paths with allowed sector turns in a finite maximal host."""

from collections import defaultdict
from functools import lru_cache


def rings(n):
    seen = set()
    for i in range(len(n)):
        if i not in seen:
            c = []
            while i not in seen:
                c.append(i)
                seen.add(i)
                i = n[i]
            yield tuple(c)


@lru_cache(None)
def options(w):
    T = sum(w)
    # All turns are integral in half-degrees. A retained j-fold star
    # requires at least j incident rays and a turn of exactly 720/j.
    allow = [(3, 3, 6, 6), (3, 6, 3, 6), (3, 6, 6, 6, 6)] + [
        (j,) * j for j in range(3, len(w) + 1) if not T % j
    ]
    seq = [0]
    for i in w[:-1]:
        seq.append(seq[-1] + i)
    index = {t: j for j, t in enumerate(seq)}
    opt = set()
    for i in seq:
        for a in allow:
            r = []
            p = i
            for k in a:
                if p not in index:
                    break
                r.append(index[p])
                p = (p + 720 // k) % T
            else:
                opt.add(tuple(sorted(r)))
    return sorted(opt)


def tiles(rows):
    k, n, o = zip(*rows)
    D = len(k)
    node = {}
    straight = {}
    step = {}
    paths = defaultdict(list)
    for j, c in enumerate(rings(n)):
        for u in c:
            node[u] = j
            step[u] = {}
        w = tuple(720 // k[d] for d in c[1:] + c[:1])
        assert sum(w) == 720
        for m in options(w):
            for i, l in zip(m, m[1:] + m[:1]):
                angle = sum(w[i:l] if i < l else w[i:] + w[:l])
                step[c[i]][c[l]] = 720 // angle
        for u in c:
            x = u
            a = 0
            while a < 360:
                x = n[x]
                a += 720 // k[x]
            if a == 360:
                straight[u] = x
    for d in range(D):
        u = d
        p = []
        seen = set()
        while node[u] not in seen:
            seen.add(node[u])
            p.append(u)
            b = o[u]
            if node[b] in seen:
                break
            paths[d].append((b, tuple(p)))
            if b not in straight:
                break
            u = straight[b]

    # The last turn can add at most 240. The first side has least start dart.
    def rec(start, d, sides, used, excess):
        for b, p in paths[d]:
            m = node[p[-1]]
            if m in used:
                break
            used = used | {m}
            if node[b] == node[start]:
                if len(sides) >= 2 and start in step[b]:
                    a = step[b][start]
                    if excess + 720 // a > 0:
                        yield sides + ((p, a),)
                break
            if node[b] in used:
                break
            if len(sides) == 4:
                continue
            for u, a in step[b].items():
                if u < start:
                    continue
                cost = excess + 720 // a - 360
                if cost + 240 <= 0:
                    continue
                yield from rec(start, u, sides + ((p, a),), used, cost)

    for d in range(D):
        yield from rec(d, d, (), set(), 360)
