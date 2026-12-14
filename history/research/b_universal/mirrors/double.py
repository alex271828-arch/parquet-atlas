"""Sweep ten lunes cut out by two icosahedral mirror systems."""

from itertools import product, combinations
from collections import defaultdict, Counter
from functools import lru_cache
import time

A = sorted([(7, 9), (2, 4), (5, 6), (7, 8), (3, 4), (7, 4), (7, 6), (5, 4), (2, 1), (10, 9)])
E = A + [(j, i) for i, j in A]
J = range(1, 11)
cross = [{(7, 4), (5, 6)}, {(4, 7), (6, 5)}]


def lune():
    ban = [
        sum(
            1 << k
            for k, (a, b) in enumerate(E)
            if (i - a) * (j - b) < 0 and {(i, j), (a, b)} not in cross
        )
        for i, j in E
    ]

    def step(l, m):
        if l == 20:
            yield m
            return
        yield from step(l + 1, m)
        if not ban[l] & m:
            yield from step(l + 1, m | (1 << l))

    return list(step(0, 0))


def states(k):
    for w in product(range(2), repeat=k):
        keep = [i for i, a in enumerate(w) if a]
        if not keep:
            yield w
        elif len(keep) == 2 and keep[1] - keep[0] == k // 2:
            yield w
        elif (
            len(keep) >= 3
            and max((i - j) % k for i, j in zip(keep, keep[-1:] + keep)) <= 2
            and (k == 6 or k == 10 and len(keep) == 5 or k == 4 and len(keep) == 4)
        ):
            yield w


L = lune()
incoming = {
    i: sorted([k for k, (a, b) in enumerate(E) if b == i], key=E.__getitem__, reverse=True) for i in J
}
outgoing = {i: sorted([k for k, (a, b) in enumerate(E) if a == i], key=E.__getitem__) for i in J}


@lru_cache(None)
def nexts(i, up, left):
    d = len(outgoing[i])
    return [(w[d + 1], w[1 : 1 + d]) for w in states(2 + 2 * d) if w[0] == up and w[d + 2 :] == left]


def transitions():
    T = {m: {} for m in L}
    opts = {()}
    for m in L:
        p = ()
        for j in J:
            p += tuple((m >> k) & 1 for k in outgoing[j])
            opts.add(p)

    def step(i, up, p, x):
        if i == 11:
            yield sum(b << k for b, k in zip(p, dirs)), x
            return
        for down, w in nexts(i, up, left[i]):
            if p + w in opts:
                yield from step(i + 1, down, p + w, x | (down << i))

    dirs = sum(outgoing.values(), [])
    for m in L:
        left = {j: tuple((m >> k) & 1 for k in incoming[j]) for j in J}
        for u in (0, 1):
            for n, x in step(1, u, (), u):
                T[m].setdefault(n, []).append(x)
    return T


def section(m, n, x):
    # Mark the rays flanked by 6 on both sides.
    rows = {}
    flags = [0, 0]
    high = 0
    for j in J:
        a = (
            [x >> (j - 1) & 1]
            + [n >> k & 1 for k in outgoing[j]]
            + [x >> j & 1]
            + [m >> k & 1 for k in incoming[j]]
        )
        f = [0] * len(a)
        if len(a) == 6 and sum(a) >= 3:
            f = [int(a[i - 1] and a[i] and a[(i + 1) % 6]) for i in range(6)]
            if sum(a) >= 5:
                high += 1
            for s, (k, b) in enumerate(((outgoing[j], n), (incoming[j], m))):
                for r, l in enumerate(k):
                    if f[1 + 3 * s + r] and l in mid and not (b >> mid[l]) & 1:
                        flags[s] |= 1 << l
        rows[j] = (sum(a), f)
    p = False
    for j in J:
        d, f = rows[j]
        if d == 2:
            continue
        if p and f[0]:
            return
        p = f[len(f) // 2]
    return (*flags, high)


mid = {}
for pair in cross:
    i, j = map(E.index, pair)
    mid[i] = j
    mid[j] = i


def stable(T):
    while True:
        S = {i for i in T if T[i]} & set().union(*(set(t) for t in T.values()))
        if S == set(T):
            return T
        T = {i: {j: v for j, v in T[i].items() if j in S} for i in S}


def swept():
    T = stable(transitions())
    out = defaultdict(lambda: defaultdict(list))
    for m, t in T.items():
        for n, opts in t.items():
            for x in opts:
                val = section(m, n, x)
                if val == None:
                    continue
                r, l, k = val
                for y in (
                    0,
                    *[1 << i for i in mid if i in (E.index((5, 6)), E.index((6, 5))) and m >> i & 1],
                ):
                    if not y & l:
                        out[m, y][n, r].append(x)
    return stable(out)


def loops():
    # Start at a least state on a closed walk. The last emitted
    # mask in a sector belongs to the meridian at its left.
    T = swept()
    import networkx as nx

    comp = {
        i: c
        for c in nx.strongly_connected_components(nx.DiGraph((i, j) for i in T for j in T[i]))
        for i in c
    }
    ranks = {i: k for k, i in enumerate(sorted(T, key=lambda i: -len(T[i])))}
    previous = {s: defaultdict(list) for s in T}
    forward = {s: defaultdict(list) for s in T}
    for i, t in T.items():
        for j, vals in t.items():
            if j not in comp[i]:
                continue
            for x in vals:
                pair = (x & 1, x >> 10)
                previous[j][pair].append(i)
                high = section(i[0], j[0], x)[-1]
                forward[i][pair].append((j, (x, j[0]), high))
    # Number of distinct words is small (five diameters, zero and two stars).
    poles = [tuple(zip(a, b)) for a in states(10) for b in states(10)]

    def backtail(ends, d):
        if d == 10:
            if start in ends[-1]:
                yield from generate(0, start, (), 0, ends)
            return
        for pair in set(w[9 - d] for w in allowed[d]):
            q = set(i for j in ends[-1] for i in previous[j][pair] if ranks[i] >= ranks[start])
            if not q:
                continue
            allowed[d + 1] = [w for w in allowed[d] if w[9 - d] == pair]
            yield from backtail(ends + [q], d + 1)

    def generate(j, i, path, num, ends):
        if j == 10:
            if num:
                yield path
            return
        u = allowed[10][0][j]
        for k, step, add in forward[i][u]:
            if k in ends[9 - j]:
                yield from generate(j + 1, k, path + (step,), num + add, ends)

    # The list of walks may still contain rotations, removed by orbits().
    for start in T:
        allowed = [poles] + [None] * 10
        yield from backtail([{start}], 0)


def minimal(path):
    return min(path[j:] + path[:j] for j in range(10))


def orbits():
    # Longitude rotation, reversal and interchange of the two poles.
    @lru_cache(None)
    def rotate(m, flip):
        return sum(
            (1 << E.index((11 - a, 11 - b) if flip else (b, a)))
            for i, (a, b) in enumerate(E)
            if m >> i & 1
        )

    @lru_cache(None)
    def reverse(x):
        return int(format(x, "011b")[::-1], 2)

    def rev(p):
        return tuple((p[j][0], rotate(p[j - 1][1], False)) for j in range(0, -10, -1))

    seen = set()
    for path in loops():
        path = minimal(path)
        if path in seen:
            continue
        flip = tuple((reverse(x), rotate(m, True)) for x, m in path)
        seen.update((path, minimal(flip), minimal(rev(path)), minimal(rev(flip))))
        yield path
