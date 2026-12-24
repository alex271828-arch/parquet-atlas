"""Local Gram matrices and closed interval covers of four-valent folds.

All dot products are enclosed by integer endpoints in units of 2^-52.
The compiled Gram test has a Python replay. Each fold resolution keeps
its own closed-cell relations and exhausts both signs of each fold.
"""

import ctypes
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path

from srp.native import library

S = 1 << 52
FULL = (-S, S)
ONE = (S, S)
ZERO = (0, 0)


# Rational bounds for regular face angles. Use Machin's identity for pi.
# On [0, 2*pi/3], bound the decreasing cosine by consecutive partial sums
# at each endpoint. The alternating tail decreases from the first term.


def atan_bounds(q, terms=64):
    x = Q(1, q)
    value = sum(((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(terms)), Q(0))
    other = value + (-1) ** terms * x ** (2 * terms + 1) / (2 * terms + 1)
    return min(value, other), max(value, other)


@lru_cache(None)
def pi_bounds():
    a, b = atan_bounds(5), atan_bounds(239)
    low, high = 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]
    # Outward coarsening avoids carrying enormous series denominators.
    scale = 1 << 128
    return Q(low.numerator * scale // low.denominator, scale), Q(
        -((-high.numerator * scale) // high.denominator), scale
    )


def cos_bounds(x, terms=32):
    term = value = Q(1)
    for k in range(1, terms + 1):
        term *= -x * x / ((2 * k - 1) * (2 * k))
        value += term
    other = value - term * x * x / ((2 * terms + 1) * (2 * terms + 2))
    return min(value, other), max(value, other)


@lru_cache(None)
def side(n, scale=S):
    """Enclose the cosine of the interior angle of a regular n-gon."""
    if not isinstance(n, int) or n < 3:
        raise ValueError("face size must be an integer >= 3")
    lo, hi = pi_bounds()
    # cos(pi-2*pi/n) = -cos(2*pi/n).
    lower = -cos_bounds(2 * lo / n)[1]
    upper = -cos_bounds(2 * hi / n)[0]
    low = lower.numerator * scale // lower.denominator
    high = -((-upper.numerator * scale) // upper.denominator)
    return low, high


# Outward interval operations and local Gram minors.


class Impossible(Exception):
    pass


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def neg(x):
    return (-x[1], -x[0])


def sub(x, y):
    return add(x, neg(y))


def mul(x, y):
    q = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(q) // S, -(-max(q) // S)


def scale(x, n):
    return (x[0] * n, x[1] * n) if n >= 0 else (x[1] * n, x[0] * n)


def div_int(x, n):
    return x[0] // n, -(-x[1] // n)


def square(x):
    lo = 0 if x[0] <= 0 <= x[1] else min(x[0] * x[0], x[1] * x[1])
    hi = max(x[0] * x[0], x[1] * x[1])
    return lo // S, -(-hi // S)


def sqrt(x):
    if x[1] < 0:
        raise Impossible
    lo = isqrt(max(0, x[0]) * S)
    hi = isqrt(x[1] * S)
    return lo, hi + (hi * hi < x[1] * S)


def meet(x, y):
    r = (max(x[0], y[0]), min(x[1], y[1]))
    if r[0] > r[1]:
        raise Impossible
    return r


R2 = sqrt((2 * S, 2 * S))
R5 = sqrt((5 * S, 5 * S))
SIDE = {
    3: (S // 2, S // 2),
    4: ZERO,
    5: div_int(sub(ONE, R5), 4),
    6: (-S // 2, -S // 2),
    8: neg(div_int(R2, 2)),
    10: neg(div_int(add(ONE, R5), 4)),
}


@lru_cache(maxsize=128)
def cosine(n):
    return SIDE[n] if n in SIDE else side(n, S)


@lru_cache(maxsize=128)
def trig(n):
    c = cosine(n)
    return c, sqrt(sub(ONE, square(c)))


def det3(a, b, c):
    return sub(add(ONE, scale(mul(mul(a, b), c), 2)), add(add(square(a), square(b)), square(c)))


@lru_cache(maxsize=32768)
def det4(a, b, c, d, e, f):
    # Off-diagonal entries 01,02,03,12,13,23; diagonal entries all one.
    result = ONE
    for x in (a, b, c, d, e, f):
        result = sub(result, square(x))
    for x, y, z in ((a, b, d), (a, c, e), (b, c, f), (d, e, f)):
        result = add(result, scale(mul(mul(x, y), z), 2))
    for x, y in ((a, f), (b, e), (c, d)):
        result = add(result, mul(square(x), square(y)))
    for x, y, z, t in ((a, b, e, f), (a, c, d, f), (b, c, d, e)):
        result = sub(result, scale(mul(mul(x, y), mul(z, t)), 2))
    return result


@lru_cache(maxsize=65536)
def contract3(a, b, c):
    """Contract a three-ray Gram matrix in the order a, b, c.

    The variables must be distinct. When two entries coincide, reference()
    updates their common domain after each individual contraction.
    """
    if det3(a, b, c)[1] < 0:
        return None, "negative_3x3_Gram_minor"
    values = [a, b, c]
    try:
        for i, j, k in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
            x, y = values[j], values[k]
            radius = sqrt(mul(meet(sub(ONE, square(x)), (0, S)), meet(sub(ONE, square(y)), (0, S))))
            centre = mul(x, y)
            values[i] = meet(values[i], (centre[0] - radius[1], centre[1] + radius[1]))
    except Impossible:
        return None, "inconsistent_Gram_bounds"
    return tuple(values), None


def reference(faces):
    """Replay the local Gram predicate with Python integers.

    Edges have length one. At vertex v, each local variable is a dot product
    between two unit incident edge rays. Across a two-faced edge vu, the dot
    product of the two neighboring rays agrees at v and u, independently of
    convexity. Disjoint-set union represents these equalities exactly.
    """
    links = defaultdict(list)
    for f in faces:
        for i, v in enumerate(f):
            links[v].append((f[i - 1], f[(i + 1) % len(f)], len(f)))
    checks = 0
    rounds = 0

    def finish(excluded, reason):
        limited = not excluded and reason == "round_limit"
        return dict(
            excluded=excluded,
            status="NO" if excluded else "UNKNOWN",
            reason=reason,
            checks=checks,
            rounds=rounds,
            resource_limited=limited,
            resource_reasons=[reason] if limited else [],
            filtering_complete=not limited,
        )

    parent = {}
    pins = []
    matrices = []

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        a, b = find(a), find(b)
        if a != b:
            parent[b] = a

    for v, arcs in links.items():
        neighbors = sorted({u for a, b, n in arcs for u in (a, b)})
        keys = {
            tuple(sorted((a, b))): ("pair", v, min(a, b), max(a, b))
            for a, b in combinations(neighbors, 2)
        }
        for key in keys.values():
            find(key)
        incoming = {b: a for a, b, n in arcs}
        outgoing = {a: b for a, b, n in arcs}
        for a, b, n in arcs:
            pins.append((keys[tuple(sorted((a, b)))], cosine(n)))
        for u in incoming.keys() & outgoing.keys():
            pair = tuple(sorted((incoming[u], outgoing[u])))
            union(keys[pair], ("edge", min(v, u), max(v, u)))
        matrices.append((neighbors, keys))
    domains = {find(k): FULL for k in parent}
    try:
        for key, value in pins:
            root = find(key)
            domains[root] = meet(domains[root], value)
        triples = []
        quads = []
        for neighbors, keys in matrices:

            def key(a, b):
                return find(keys[tuple(sorted((a, b)))])

            triples.extend(
                (key(a, b), key(a, c), key(b, c)) for a, b, c in combinations(neighbors, 3)
            )
            quads.extend(
                (key(a, b), key(a, c), key(a, d), key(b, c), key(b, d), key(c, d))
                for a, b, c, d in combinations(neighbors, 4)
            )
        # Identical local constraints need only be visited once per round.
        triples = list(dict.fromkeys(triples))
        quads = list(dict.fromkeys(quads))
        changed = True
        while changed and rounds < 32:
            rounds += 1
            changed = False
            for keys in triples:
                checks += 1
                a, b, c = (domains[k] for k in keys)
                if keys[0] != keys[1] and keys[0] != keys[2] and keys[1] != keys[2]:
                    narrowed, reason = contract3(a, b, c)
                    if reason:
                        return finish(True, reason)
                    if narrowed != (a, b, c):
                        changed = True
                        domains.update(zip(keys, narrowed))
                    continue
                if det3(a, b, c)[1] < 0:
                    return finish(True, "negative_3x3_Gram_minor")
                for i in range(3):
                    z = keys[i]
                    x, y = (domains[keys[j]] for j in range(3) if j != i)
                    # z lies in xy +/- sqrt((1-x^2)(1-y^2)). Both signs retained.
                    radius = sqrt(
                        mul(
                            meet(sub(ONE, square(x)), (0, S)),
                            meet(sub(ONE, square(y)), (0, S)),
                        )
                    )
                    centre = mul(x, y)
                    new = meet(domains[z], (centre[0] - radius[1], centre[1] + radius[1]))
                    if new != domains[z]:
                        changed = True
                        domains[z] = new
            for keys in quads:
                checks += 1
                lo, hi = det4(*(domains[k] for k in keys))
                if lo > 0 or hi < 0:
                    return finish(True, "nonzero_4x4_Gram_determinant")
    except Impossible:
        return finish(True, "inconsistent_Gram_bounds")
    return finish(False, "round_limit" if changed else "unresolved")


@lru_cache(1)
def native():
    fn = library(Path(__file__).parent / "gram.cpp").srp_local_gram
    num, buf, ptr = ctypes.c_int, ctypes.c_char_p, ctypes.POINTER
    fn.argtypes = (num, buf, num, buf, ptr(ctypes.c_int64), num, ptr(num), ptr(num))
    fn.restype = num
    cosines = [(0, 0)] * 3 + [cosine(n) for n in range(3, 12)]
    constants = (ctypes.c_int64 * 24)(*(x for interval in cosines for x in interval))
    return fn, constants


def check(faces):
    backend = native()
    try:
        sizes = bytes(map(len, faces))
        vertices = b"".join(map(bytes, faces))
    except (ValueError, OverflowError, TypeError):
        return reference(faces)
    fn, cosines = backend
    rounds, checks = ctypes.c_int(), ctypes.c_int()
    code = fn(
        len(sizes),
        sizes,
        len(vertices),
        vertices,
        cosines,
        32,
        ctypes.byref(rounds),
        ctypes.byref(checks),
    )
    if code not in range(5):
        return reference(faces)
    reason = (
        "unresolved",
        "inconsistent_Gram_bounds",
        "negative_3x3_Gram_minor",
        "nonzero_4x4_Gram_determinant",
        "round_limit",
    )[code]
    excluded = code in (1, 2, 3)
    return dict(
        excluded=excluded,
        reason=reason,
        status="NO" if excluded else "UNKNOWN",
        checks=checks.value,
        rounds=rounds.value,
        resource_limited=code == 4,
        resource_reasons=[reason] if code == 4 else [],
        filtering_complete=code != 4,
    )


# Four-valent folds and compatibility across edges.


def div_positive(x, y):
    quotients = [(u * S, v) for u in x for v in y]
    return min(a // b for a, b in quotients), max(-(-a // b) for a, b in quotients)


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def crossed(a, b, c, d, x, y):
    """Certify a crossing using strict cofactor signs.

    Gram order is the cyclic ray order. Off-diagonals are a,x,d,b,y,c.
    adj(G)[:,0] is a null vector when rank(G)=3. Its signs ++-- or +--+
    force a positive combination in two nonadjacent face sectors.
    """
    if det3(b, c, y)[0] <= 0:
        return False
    by, cy, bc = mul(b, y), mul(c, y), mul(b, c)
    b_cy, c_by, bc_y = sub(b, cy), sub(c, by), sub(bc, y)
    c20 = add(sub(mul(a, b_cy), mul(x, sub(ONE, square(y)))), mul(d, c_by))
    if c20[1] >= 0:
        return False
    c10 = sub(sub(mul(x, b_cy), mul(a, sub(ONE, square(c)))), mul(d, bc_y))
    c30 = sub(sub(mul(x, c_by), mul(a, bc_y)), mul(d, sub(ONE, square(b))))
    return (c10[0] > 0 and c30[1] < 0) or (c10[1] < 0 and c30[0] > 0)


class FoldCover:
    """Cover both opposite-ray dot products at a four-valent vertex.

    Each variable ranges over closed cells in [-1,1]. The Gram equation
    relates the two variables, and shared edges identify variables across
    stars. Failure requires exhaustion of at least one connected component.
    """

    def __init__(self, bins, node_limit=4096):
        if bins < 2 or bins > 4096 or bins & (bins - 1):
            raise ValueError("Fold resolution must be a power of two between 2 and 4096")
        self.bins = bins
        self.node_limit = node_limit
        self.step = 2 * S // bins
        self.full_mask = (1 << bins) - 1
        self.component_cache = {}

    def cells(self, interval):
        lo, hi = interval
        first = max(0, -(-(lo + S) // self.step) - 1)
        last = min(self.bins - 1, (hi + S) // self.step)
        return ((1 << (last - first + 1)) - 1) << first if first <= last else 0

    @lru_cache(None)
    def rows(self, sizes):
        a, b, c, d = (cosine(k) for k in sizes)
        product1 = add(mul(a, d), mul(b, c))
        product2 = add(mul(a, c), mul(b, d))
        result = []
        for i in range(self.bins):
            x = (-S + i * self.step, -S + (i + 1) * self.step)
            D1, D2 = det3(a, b, x), det3(c, d, x)
            if D1[1] < 0 or D2[1] < 0:
                result.append(0)
                continue
            den = sub(ONE, square(x))
            if den[0] <= 0:
                result.append(self.full_mask)
                continue
            centre = sub(product1, mul(x, product2))
            rad = sqrt(mul((max(0, D1[0]), D1[1]), (max(0, D2[0]), D2[1])))
            plus = self.cells(div_positive(add(centre, rad), den))
            minus = self.cells(div_positive(sub(centre, rad), den))
            result.append(plus | minus)
        return tuple(result)

    @lru_cache(None)
    def relation(self, sizes):
        forward = self.rows(sizes)
        inverse = self.rows(sizes[1:] + sizes[:1])
        reverse = [0] * self.bins
        result = []
        for i, m in enumerate(forward):
            bit = 1 << i
            keep = 0
            for j in indices(m):
                if inverse[j] & bit:
                    keep |= 1 << j
                    reverse[j] |= bit
            result.append(keep)
        return tuple(result), tuple(reverse)

    def check(self, faces):
        arcs = defaultdict(dict)
        for f in faces:
            for i, v in enumerate(f):
                arcs[v][f[i - 1]] = (f[(i + 1) % len(f)], len(f))
        parent = {}

        def root(k):
            parent.setdefault(k, k)
            while k != parent[k]:
                parent[k] = parent[parent[k]]
                k = parent[k]
            return k

        def local(v, a, b):
            return (v, min(a, b), max(a, b))

        def merge(x, y):
            parent[root(x)] = root(y)

        pins = []
        stars = []
        for v, arc in arcs.items():
            rays = []
            sizes = []
            r = min(arc)
            for _ in arc:
                rays.append(r)
                r, size = arc[r]
                sizes.append(size)
            if r != rays[0] or len(set(rays)) != len(arc):
                raise ValueError("not one cyclic fan")
            for i, u in enumerate(rays):
                pins.append((local(v, u, rays[(i + 1) % len(rays)]), sizes[i]))
                merge(
                    local(v, rays[i - 1], rays[(i + 1) % len(rays)]),
                    ("edge", min(v, u), max(v, u)),
                )
            if len(rays) == 4:
                stars.append(
                    (
                        local(v, rays[0], rays[2]),
                        local(v, rays[1], rays[3]),
                        tuple(sizes),
                    )
                )
        domains = {}
        for key, n in pins:
            k = root(key)
            domains[k] = domains.get(k, self.full_mask) & self.cells(cosine(n))
        rules = []
        for x, y, sizes in stars:
            x, y = root(x), root(y)
            domains.setdefault(x, self.full_mask)
            domains.setdefault(y, self.full_mask)
            table, back = self.embedded_relation(sizes)
            if x == y:
                domains[x] &= sum(1 << i for i, m in enumerate(table) if m & (1 << i))
            else:
                rules.append((x, y, table, back))

        def possible(ds, rules, degree):
            """Return False only for an empty component and None at the node limit."""
            nonlocal nodes
            if nodes >= self.node_limit:
                return None
            nodes += 1
            if any(not v for v in ds.values()):
                return False
            changed = True
            while changed:
                changed = False
                for x, y, f, b in rules:
                    for a, c, t, back in ((x, y, f, b), (y, x, b, f)):
                        before = ds[a]
                        other = ds[c]
                        if other.bit_count() < before.bit_count():
                            support = 0
                            for j in indices(other):
                                support |= back[j]
                                if support & before == before:
                                    break
                            after = before & support
                        else:
                            after = sum(1 << i for i in indices(before) if t[i] & other)
                        if not after:
                            return False
                        if after != before:
                            ds[a] = after
                            changed = True
            options = [
                (ds[k].bit_count(), -v, k) for k, v in degree.items() if ds[k].bit_count() > 1
            ]
            if not options:
                return True
            _, _, k = min(options)
            for i in indices(ds[k]):
                child = ds.copy()
                child[k] = 1 << i
                outcome = possible(child, rules, degree)
                if outcome is not False:
                    return outcome
            return False

        components = 0
        graph = defaultdict(set)
        for x, y, _, _ in rules:
            graph[x].add(y)
            graph[y].add(x)
        unseen = set(graph)
        groups = []
        while unseen:
            group = {min(unseen)}
            todo = list(group)
            for v in todo:
                for u in graph[v] - group:
                    group.add(u)
                    todo.append(u)
            unseen -= group
            groups.append(group)
        result = True
        total_nodes = 0
        if any(not d for d in domains.values()):
            result = False
        else:
            for group in sorted(groups, key=lambda g: (len(g), min(g))):
                components += 1
                local_rules = [r for r in rules if r[0] in group]
                degree = Counter(v for r in local_rules for v in r[:2])
                nodes = 0
                variables = sorted(group)
                renumber = {v: i for i, v in enumerate(variables)}
                # Table objects are immutable and retained by their relation-provider caches.
                # Equal keys give an explicit order-preserving variable bijection of
                # the exact same finite CSP, including every initial domain.
                signature = (
                    tuple(domains[v] for v in variables),
                    tuple(
                        sorted(
                            (renumber[x], renumber[y], id(f), id(b)) for x, y, f, b in local_rules
                        )
                    ),
                )
                if signature in self.component_cache:
                    verdict, nodes = self.component_cache[signature]
                else:
                    verdict = possible({v: domains[v] for v in group}, local_rules, degree)
                    if len(self.component_cache) >= 10000:
                        self.component_cache.clear()
                    self.component_cache[signature] = (verdict, nodes)
                total_nodes += nodes
                if verdict is False:
                    result = False
                    break
                if verdict is None:
                    result = None

        return dict(
            excluded=result is False,
            reason="empty bin CSP"
            if result is False
            else "node limit"
            if result is None
            else "consistent bins",
            nodes=total_nodes,
            bins=self.bins,
            node_budget=self.node_limit,
            stars=len(stars),
            components=components,
        )

    @lru_cache(None)
    def embedded_relation(self, sizes):
        forward, _ = self.relation(sizes)
        a, b, c, d = (cosine(n) for n in sizes)
        result = []
        reverse = [0] * self.bins
        for i, mask in enumerate(forward):
            x = (-S + i * self.step, -S + (i + 1) * self.step)
            kept = 0
            bit = 1 << i
            for j in indices(mask):
                y = (-S + j * self.step, -S + (j + 1) * self.step)
                if not crossed(a, b, c, d, x, y):
                    kept |= 1 << j
                    reverse[j] |= bit
            result.append(kept)
        return tuple(result), tuple(reverse)
