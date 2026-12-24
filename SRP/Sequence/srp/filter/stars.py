"""Local vertex links and the network of scalar products shared across edges.

A variable at uv is the dot product of the two unit rays flanking uv at u.
The two faces at uv determine the same product at v. The fragment test
propagates constraints from individual links and odd circuits. The network
test also imposes chord identities and any pins supplied by panel covers.
"""

import ctypes
import hashlib
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from flint import arb, ctx, fmpq

from srp.native import library

from . import folds
from .certificates import S as TRIG_SCALE
from .certificates import cosine, fingerprint

GRIDS = (128, 256, 512)
BUDGETS = (128, 512, 1024)
WORD_MASK = (1 << 64) - 1
FORMAT = "shared-star-network-v1"


def edge(a, b):
    return (a, b) if a < b else (b, a)


def representative(parent, e):
    """Find the class of edges identified by opposite pairs in four-valent links."""
    parent.setdefault(e, e)
    while parent[e] != e:
        parent[e] = parent[parent[e]]
        e = parent[e]
    return e


def map_stars(faces):
    """Return the cyclic neighbors and sector sizes from coherent face cycles."""
    arcs = defaultdict(dict)
    for face in faces:
        for i, v in enumerate(face):
            prev, nxt = face[i - 1], face[(i + 1) % len(face)]
            if prev in arcs[v]:
                raise ValueError("inconsistent face orientation")
            arcs[v][prev] = nxt, len(face)
    stars = {}
    for v, arc in arcs.items():
        root = current = min(arc)
        neighbors, sizes = [], []
        while current not in neighbors:
            if current not in arc:
                raise ValueError("open vertex link")
            neighbors.append(current)
            current, size = arc[current]
            sizes.append(size)
        if current != root or len(neighbors) != len(arc) or not 3 <= len(arc) <= 5:
            raise ValueError("unsupported vertex link")
        stars[v] = neighbors, sizes
    return stars


def model(allstars, *, edge_variables=False):
    """Index the flanking products, identifying opposite edges at four-valent links.

    Trivalent links fix a product. Four- and five-valent links contribute
    Gram conditions on pairs and triples of products, respectively.
    """
    parent = {}
    pins = []
    rows = []
    trip = []

    for v, (r, s) in allstars.items():
        edges = [edge(v, u) for u in r]
        k = len(s)
        if k == 3:
            for j, e in enumerate(edges):
                pins.append((e, s[(j + 1) % 3]))
        if k == 4:
            for j in (0, 1):
                parent[representative(parent, edges[j])] = representative(parent, edges[j + 2])
            rows.append((edges[1], edges[0], tuple(s)))
        if k == 5:
            for j in range(5):
                size = tuple(s[(j + i) % 5] for i in range(3))
                trip.append((edges[(j + 1) % 5], edges[(j + 2) % 5], edges[(j + 4) % 5], size))
    idx = {}

    def variable(e):
        return idx.setdefault(representative(parent, e), len(idx))

    pairs = [(variable(e), variable(f), s) for e, f, s in rows]
    tern = [(variable(e), variable(f), variable(h), s) for e, f, h, s in trip]
    pin = [(variable(e), k) for e, k in pins]
    if edge_variables:
        return {e: variable(e) for e in parent}, pairs, tern, pin
    return len(idx), pairs, tern, pin


def check_fragments(star_map):
    """Narrow the domains by Gram projections until a domain is empty or we stop."""
    n, pairs, triples, trivalent = model(star_map)
    domains = [ANY] * n
    trace = []

    def narrow(variable, allowed, reason):
        before = domains[variable]
        domains[variable] = meet(before, allowed)
        if before != domains[variable]:
            trace.append({"variable": variable, "after": domains[variable], "rule": reason})
        return bool(domains[variable])

    def outcome(empty):
        result = dict(
            method="odd-circuit Gram propagation",
            status="empty" if empty else "undecided",
            domain_updates=len(trace),
        )
        if empty:
            result.update(
                scale=GRAM_SCALE,
                trace=trace,
                four_stars=pairs,
                five_star_minors=triples,
                trivalent_pins=trivalent,
                marked_stars=star_map,
            )
        return result

    for variable, size in trivalent:
        if not narrow(variable, (enc(ANGLE[size]),), ["trivalent", size]):
            return outcome(True)
    for variable, bound in odd_pins(graphs(pairs)):
        if not narrow(variable, (bound,) if bound is not None else (), ["odd circuit", bound]):
            return outcome(True)
    if not trace:
        return outcome(False)

    rules = []
    mirrors = []
    for x, y, sizes in pairs:
        a, b, c, d = [("s", k) for k in sizes]
        rules.append((("v", x), ("v", y), d, a, b, c))
        # At opposite rays with equal projections onto both remaining rays,
        # injectivity forces opposite normal components.
        if a == b and c == d:
            mirrors.append((x, y, a, c))
        if a == d and b == c:
            mirrors.append((y, x, a, b))
    for x, y, z, sizes in triples:
        a, b, c = [("s", k) for k in sizes]
        rules.append((("v", x), ("v", y), ("v", z), a, b, c))
    for _ in range(14):
        previous = len(trace)
        for target, axis, a, b in mirrors:
            if domains[axis] == ANY:
                continue
            allowed = merge(box for t in domains[axis] for box in equal_projections(a, b, t))
            if not narrow(target, allowed, ["equal projections", axis, a, b]):
                return outcome(True)
        for x, y, z, a, b, c in rules:
            # Fix the other five scalar products and project onto the middle two rays.
            for target, inputs in (
                (z, (a, x, b, y, c)),
                (x, (a, z, y, b, c)),
                (y, (a, b, x, z, c)),
            ):
                if target[0] != "v":
                    continue
                args = [domains[i] if kind == "v" else ((kind, i),) for kind, i in inputs]
                if ANY in args or prod(map(len, args)) > 96:
                    continue
                allowed = merge(box for values in product(*args) for box in solve_minor(*values))
                if not narrow(target[1], allowed, ["Gram minor", inputs]):
                    return outcome(True)
        if len(trace) == previous:
            break
    return outcome(False)


def check_network(faces, *, grids=GRIDS, budgets=BUDGETS, pins=()):
    """Intersect cover pins and the affine consequences of all regular faces."""
    stars = map_stars(faces)
    if not stars:
        raise ValueError("an empty star collection has no constraints")
    for v, (rays, word) in stars.items():
        if (
            len(rays) != len(word)
            or len(set(rays)) != len(rays)
            or v in rays
            or not 3 <= len(rays) <= 5
            or any(not 3 <= s <= 11 for s in word)
        ):
            raise ValueError("invalid cyclic regular-face star")
    variables, pairs, triples, fixed = model(stars, edge_variables=True)
    nv = 1 + max(variables.values())
    if len(grids) != len(budgets) or not grids:
        raise ValueError("a positive budget is required for every grid")
    if any(n not in GRIDS for n in grids) or any(
        type(b) is not int or not 1 <= b < 1 << 30 for b in budgets
    ):
        raise ValueError("invalid grid or budget")
    keys = {}
    rules = []
    for *vs, word in pairs + triples:
        rules.append((keys.setdefault(tuple(word), len(keys)), *vs))
    normalized = []
    for row in pins:
        if row["bins"] != 128:
            raise ValueError("panel pins must use the 128-bin grid")
        v, mask = variables[tuple(sorted(row["edge"]))], int(row["mask"])
        if not 0 <= v < nv or not 0 <= mask < 1 << 128:
            raise ValueError("invalid panel pin")
        normalized.append((v, mask))

    by_mode = {}
    table_lines = []
    for word in keys:
        args = []
        for n in word:
            args.extend((n, *folds.cosine(n)))
        if len(word) == 3:
            args.extend((0, 0, 0))
        table_lines.append(" ".join(map(str, args)))
    rule_lines = [" ".join(map(str, row)) for row in rules]
    report = dict(
        excluded=False,
        reason="star_network_undecided",
        variables=nv,
        binary_rules=len(pairs),
        ternary_rules=len(triples),
        pin_count=len(normalized),
        attempts=[],
    )
    for bins, budget in zip(grids, budgets):
        eliminate = bins >= 256
        if eliminate not in by_mode:
            rows = derive_equations(faces, variables, eliminate=eliminate)
            equations = _affine(rows, nv)
            lines = [" ".join(map(str, row)) for row in equations]
            by_mode[eliminate] = lines, len(rows) - len(equations)
        eq_lines, dropped = by_mode[eliminate]
        domains = {}
        cover = folds.FoldCover(bins)

        def pin(v, mask):
            domains[v] = domains.get(v, cover.full_mask) & mask

        for v, n in fixed:
            pin(v, cover.cells(folds.cosine(n)))
        for v, mask in normalized:
            pin(v, _expand(mask, bins))
        pin_lines = []
        for v, mask in sorted(domains.items()):
            pin_lines.append(
                " ".join(map(str, (v, *((mask >> i) & WORD_MASK for i in range(0, bins, 64)))))
            )
        modes = (("affine", eq_lines), ("stars", [])) if eq_lines else (("stars", []),)
        for mode, active in modes:
            header = f"{len(keys)} {nv} {len(rules)} {len(domains)} {len(active)}"
            stream = "\n".join((header, *table_lines, *rule_lines, *pin_lines, *active)).encode()
            nodes, limited = ctypes.c_int(), ctypes.c_int()
            decision = native(bins)(stream, budget, ctypes.byref(nodes), ctypes.byref(limited))
            if decision not in (0, 1):
                raise RuntimeError("could not evaluate the certified shared star network")
            attempt = dict(
                bins=bins,
                budget=budget,
                mode=mode,
                nodes=nodes.value,
                affine_rows=len(active),
                omitted_affine_rows=dropped if mode == "affine" else 0,
                outcome="exhausted"
                if decision
                else ("node_limit" if limited.value else "compatible_bins"),
            )
            report["attempts"].append(attempt)
            if decision:
                report.update(
                    excluded=True,
                    reason="inconsistent_shared_star_network",
                    certificate=dict(
                        format=FORMAT,
                        instance_sha256=hashlib.sha256(stream).hexdigest(),
                        **attempt,
                    ),
                )
                report["certificate"]["faces_sha256"] = fingerprint(faces)
                return report
    return report


# Outward Gram projections and the alternating four-star circuit identity.
GRAM_SCALE = 1 << 37
ANY = ((-GRAM_SCALE, GRAM_SCALE),)
with ctx.workprec(120):
    ANGLE = {3: arb(1) / 2, 4: arb(0), 5: (1 - arb(5).sqrt()) / 4, 6: -arb(1) / 2}
    ANGLE.update({n: -(2 * arb.pi() / n).cos() for n in range(7, 12)})


def enc(v):
    if not v.is_finite():
        return -GRAM_SCALE, GRAM_SCALE
    low = max(-GRAM_SCALE, int((v.lower().fmpq() * GRAM_SCALE).floor()))
    high = min(GRAM_SCALE, int((v.upper().fmpq() * GRAM_SCALE).ceil()))
    return (low, high) if low <= high else None


@lru_cache(16384)
def ball(v):
    return arb(fmpq(v[0], GRAM_SCALE)).union(arb(fmpq(v[1], GRAM_SCALE)))


def interval(v):
    return ANGLE[v[1]] if v[0] == "s" else ball(v)


def merge(xs):
    out = []
    for a, b in sorted(set(x for x in xs if x is not None)):
        if out and a <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(b, out[-1][1]))
        else:
            out.append((a, b))
    return tuple(out) if len(out) <= 40 else ((out[0][0], out[-1][1]),)


def meet(a, b):
    # Exact intersection of the two unions on the dyadic lattice.
    return merge((max(x, p), min(y, q)) for x, y in a for p, q in b if x <= q and p <= y)


@lru_cache(maxsize=32768)
def solve_minor(a, b, c, d, e):
    """Enclose P.S given P.Q=a, P.R=b, Q.R=c, S.Q=d and S.R=e."""
    a, b, c, d, e = map(interval, (a, b, c, d, e))
    den = 1 - c * c
    if not den > 0:
        return ANY
    p = den - a * a - b * b + 2 * a * b * c
    q = den - d * d - e * e + 2 * d * e * c
    if p < 0 or q < 0:
        return ()
    rad = (p.nonnegative_part() * q.nonnegative_part()).sqrt()
    center = a * d + b * e - c * (a * e + b * d)
    return merge(enc((center + sg * rad) / den) for sg in (-1, 1))


@lru_cache(8192)
def equal_projections(a, b, axis):
    """Product of distinct unit rays with equal projections on a common plane."""
    a, b, t = map(interval, (a, b, axis))
    den = 1 - t * t
    if not den > 0:
        return ANY
    result = enc(2 * (a * a + b * b - 2 * a * b * t) / den - 1)
    return () if result is None else (result,)


def graphs(pairs):
    G = defaultdict(list)
    for x, y, s in pairs:
        a, b, c, d = s
        if a == c and b == d:
            v = ANGLE[a] + ANGLE[b]
            if v.contains(0):
                continue
            val = v * v
            G[x].append((y, val))
            G[y].append((x, val))
    return G


def odd_pins(G):
    # 1+x_i = coeff_i * t^(sig_i). An odd circuit fixes t^2.
    seen = set()
    for root in G:
        if root in seen:
            continue
        coeff = {root: (arb(1), 1)}
        q = [root]
        seed = None
        for i in q:
            a, s = coeff[i]
            for j, val in G[i]:
                if j not in coeff:
                    coeff[j] = (val / a, -s)
                    q.append(j)
                else:
                    b, ss = coeff[j]
                    if ss == s and seed is None:
                        seed = (val / (a * b) if s == 1 else (a * b) / val).sqrt()
        seen.update(q)
        if seed is not None and seed > 0:
            for i, (a, s) in coeff.items():
                yield i, enc((a * seed if s == 1 else a / seed) - 1)


# Exact coefficients of affine relations for unit regular polygons of sizes 3 through 11.
# Reduce powers of phi, sqrt(2) and 2*cos(2*pi/n) for n = 7, 9, 11.
# Equality after reduction implies equality at the chosen real roots.
# A scalar is its integral coefficient vector in the mixed-radix power basis.
# The first two entries are coefficients in Z[phi]. Trailing higher zero
# coordinates are discarded. Keep both low entries for deterministic ordering.
ZERO, ONE, TWO, PHI = (0, 0), (1, 0), (2, 0), (0, 1)
REDUCE = ((1, 1), (2, 0), (1, 2, -1), (-1, 3, 0), (-1, -3, 3, 4, -1))
STRIDES = (1, 2, 4, 12, 36)
OUTPUT_SCALE = 1 << 20


def clean(values):
    end = len(values)
    while end > 2 and values[end - 1] == 0:
        end -= 1
    return tuple(values[:end])


def integer(n):
    return n, 0


@lru_cache(maxsize=65536)
def add(a, b):
    if len(a) == len(b) == 2:
        return a[0] + b[0], a[1] + b[1]
    if len(a) < len(b):
        a, b = b, a
    return clean([a[i] + b[i] for i in range(len(b))] + list(a[len(b) :]))


@lru_cache(maxsize=32768)
def neg(a):
    return tuple(-x for x in a)


def sub(a, b):
    return add(a, neg(b))


@lru_cache(maxsize=256)
def power_terms(which, degree):
    reduction = REDUCE[which]
    if degree < len(reduction):
        return ((degree, 1),)
    terms = {}
    for i, c in enumerate(reduction):
        if c:
            for j, v in power_terms(which, degree - len(reduction) + i):
                terms[j] = terms.get(j, 0) + c * v
    return tuple((j, v) for j, v in terms.items() if v)


@lru_cache(maxsize=32768)
def monomial_product(i, j):
    factors = []
    for k, (stride, poly) in enumerate(zip(STRIDES, REDUCE)):
        power = (i // stride) % len(poly) + (j // stride) % len(poly)
        if power:
            factors.append([(p * stride, v) for p, v in power_terms(k, power)])
    result = []
    for term in product(*factors):
        v = 1
        for _, c in term:
            v *= c
        result.append((sum(p for p, _ in term), v))
    return tuple(result)


@lru_cache(maxsize=65536)
def mul(a, b):
    if len(a) == len(b) == 2:
        return a[0] * b[0] + a[1] * b[1], a[0] * b[1] + a[1] * (b[0] + b[1])
    if a == ZERO or b == ZERO:
        return ZERO
    if a == ONE:
        return b
    if b == ONE:
        return a
    out = {}
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    for k, c in monomial_product(i, j):
                        out[k] = out.get(k, 0) + c * x * y
    return clean([out.get(k, 0) for k in range(max(1, max(out, default=0)) + 1)])


def twice_cos(n):
    low = {3: integer(-1), 4: ZERO, 5: (-1, 1), 6: ONE, 10: PHI}
    if n in low:
        return low[n]
    index = {7: 4, 8: 2, 9: 12, 11: 36}[n]
    return (0,) * index + (1,)


def primitive(row, pivot):
    """Normalize a row by a nonzero scalar without introducing fractions."""
    lead = row[pivot]
    if len(lead) == 2:
        a, b = lead
        sign = 1 if a * a + a * b - b * b > 0 else -1
        conj = (sign * (a + b), -sign * b)
        row = {k: mul(q, conj) for k, q in row.items()}
    div = 0
    for q in row.values():
        for x in q:
            div = gcd(div, x)
    return {k: tuple(x // div for x in q) for k, q in row.items()}


def interval_mul(a, b):
    t = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(t) // TRIG_SCALE, -(-max(t) // TRIG_SCALE)


@lru_cache(maxsize=180)
def monomial_bounds(k):
    if k == 0:
        return TRIG_SCALE, TRIG_SCALE
    phi = (TRIG_SCALE + isqrt(5 * TRIG_SCALE**2)) // 2
    rt2 = isqrt(2 * TRIG_SCALE**2)
    values = [(phi, phi + 1), (rt2, rt2 + 1)]
    values.extend(tuple(2 * x for x in cosine(n, 1)) for n in (7, 9, 11))
    result = (TRIG_SCALE, TRIG_SCALE)
    for stride, poly, base in zip(STRIDES, REDUCE, values):
        for _ in range((k // stride) % len(poly)):
            result = interval_mul(result, base)
    return result


@lru_cache(maxsize=65536)
def bounds(q):
    lo = hi = 0
    for i, a in enumerate(q):
        if a:
            l, r = monomial_bounds(i)
            x, y = a * l, a * r
            lo += min(x, y)
            hi += max(x, y)
    return lo * OUTPUT_SCALE // TRIG_SCALE, -(-hi * OUTPUT_SCALE // TRIG_SCALE)


# Chord identities and elimination of unknown squared distances.
@lru_cache(maxsize=9)
def polygon(n):
    """Coordinates of every corner in the generally oblique unit basis p1,p[-1]."""
    t = twice_cos(n)
    xs = [(ZERO, ZERO), (ONE, ZERO)]
    old = (ONE, ZERO)
    step = (t, ONE)
    for _ in range(2, n):
        xs.append(tuple(add(a, b) for a, b in zip(xs[-1], step)))
        old, step = step, tuple(sub(mul(t, a), b) for a, b in zip(step, old))
    return tuple(xs)


@lru_cache(maxsize=128)
def chord(n, i):
    a, b = polygon(n)[min(i % n, (-i) % n)]
    return sub(add(mul(a, a), mul(b, b)), mul(twice_cos(n), mul(a, b)))


@lru_cache(maxsize=8192)
def crossing(n, i, m, j):
    a, b = polygon(n)[i]
    c, d = polygon(m)[j]
    base = sub(add(chord(n, i), chord(m, j)), mul(TWO, mul(a, c)))
    base = add(base, mul(twice_cos(m), mul(a, d)))
    base = add(base, mul(twice_cos(n), mul(b, c)))
    return base, neg(mul(TWO, mul(b, d)))


def pair_expressions(faces):
    oriented = {(f[i - 1], v): (f, i) for f in faces for i, v in enumerate(f)}
    expressions = defaultdict(set)
    for f in faces:
        for i, v in enumerate(f):
            for j in range(i):
                expressions[edge(v, f[j])].add((chord(len(f), i - j), ZERO, None))
    for (a, b), (f, i) in oriented.items():
        if a >= b:
            continue
        g, k = oriented[b, a]
        for x in range(2, len(f)):
            v = f[(i - 1 + x) % len(f)]
            for y in range(2, len(g)):
                w = g[(k - y) % len(g)]
                A, B = crossing(len(f), x, len(g), y)
                expressions[edge(v, w)].add((A, B, (a, b)))
    return expressions


def internal_columns(faces, edge_vars):
    """Number the flanking-product classes in a fixed sparse-elimination order."""
    parent = {}
    # The sparse pivots depend on the order of the columns. Compute the
    # representatives in face order, then translate to network indices.
    links = defaultdict(dict)
    for f in faces:
        for i, v in enumerate(f):
            links[v][f[i - 1]] = f[(i + 1) % len(f)]
    for v, rays in links.items():
        if len(rays) == 4:
            for a, b in rays.items():
                parent[representative(parent, edge(v, a))] = representative(
                    parent, edge(v, rays[b])
                )
    representatives = {k: representative(parent, k) for k in edge_vars}
    index = {k: i for i, k in enumerate(sorted(set(representatives.values())))}
    columns = {e: index[k] for e, k in representatives.items()}
    translated = {col: edge_vars[e] for e, col in columns.items()}
    if any(translated[col] != edge_vars[e] for e, col in columns.items()):
        raise ValueError("inconsistent four-star edge variables")
    return columns, translated


def combine(terms):
    result = {}
    for scalar, form in terms:
        for i, q in form:
            result[i] = add(result.get(i, ZERO), mul(scalar, q))
    return tuple(sorted((i, q) for i, q in result.items() if q != ZERO))


@lru_cache(maxsize=1)
def _sparse_transport(faces, column_items):
    """Keep one map's exact sparse forms across the quick and final grids."""
    columns = dict(column_items)
    variables = sorted({v for f in faces for v in f})
    known = {(v, v): () for v in variables}
    equations = set()

    def record(pair, form):
        old = known.get(pair)
        if old is None:
            if len(form) <= 4:
                known[pair] = form
        elif old != form:
            diff = combine(((ONE, old), (integer(-1), form)))
            if diff and sum(i >= 0 for i, _ in diff) <= 3:
                equations.add(diff)
            if (len(form), form) < (len(old), old):
                known[pair] = form

    for pair, forms in pair_expressions(faces).items():
        for a, b, e in sorted(forms, key=repr):
            terms = [(-1, a)] if a != ZERO else []
            if b != ZERO:
                terms.append((columns[e], b))
            record(pair, tuple(terms))
    for _ in range(2):
        for f in faces:
            if len(f) < 4:
                continue
            s = add(ONE, twice_cos(len(f)))
            for j in range(len(f)):
                four = [f[(j + k) % len(f)] for k in range(4)]
                for v in variables:
                    keys = [edge(v, w) for w in four]
                    a, b, c, d = [known.get(key) for key in keys]
                    if a is not None and b is not None and c is not None:
                        record(keys[3], combine(((ONE, a), (neg(s), b), (s, c))))
                    elif a is None and b is not None and c is not None and d is not None:
                        record(keys[0], combine(((ONE, d), (neg(s), c), (s, b))))
    return known, frozenset(equations)


def transport(faces, columns, eliminate):
    # Elimination leaves the cached sparse equations and distance forms intact.
    known, equations = _sparse_transport(tuple(map(tuple, faces)), tuple(sorted(columns.items())))
    if not eliminate:
        return equations
    return equations | additional(faces, known, equations, 1 + max(columns.values()))


def derive_equations(faces, edge_vars, *, eliminate=False):
    """Return (low constant, high constant, [(variable,low,high), ...]) enclosures."""
    if not edge_vars:
        return []
    columns, translated = internal_columns(faces, edge_vars)
    exact = transport(faces, columns, eliminate)
    rows = set()
    for form in exact:
        constant = (0, 0)
        coefficients = []
        for i, q in form:
            low, high = bounds(q)
            if i == -1:
                constant = low, high
            else:
                coefficients.append((translated[i], low, high))
        magnitude = max(map(abs, constant)) + sum(max(abs(a), abs(b)) for _, a, b in coefficients)
        if magnitude < (1 << 50):
            rows.add((*constant, tuple(sorted(coefficients))))
    return sorted(rows)


# Fraction-free elimination of unknown squared distances.
def additional(faces, known, existing, n):
    unknown = {}
    rows = []
    vs = sorted({v for f in faces for v in f})

    def missing(pair):
        return unknown.setdefault(pair, n + len(unknown))

    for face in faces:
        if len(face) < 4:
            continue
        s = add(ONE, twice_cos(len(face)))
        for j in range(len(face) - 3):
            for v in vs:
                row = {}
                for w, co in zip(face[j : j + 4], (integer(-1), s, neg(s), ONE)):
                    pair = (w, v) if w < v else (v, w)
                    form = known.get(pair)
                    if form is None:
                        form = ((missing(pair), ONE),)
                    for i, q in form:
                        row[i] = add(row.get(i, ZERO), mul(co, q))
                row = {i: q for i, q in row.items() if q != ZERO}
                if row:
                    rows.append(row)
    rows.extend(dict(form) for form in sorted(existing))
    counts = Counter(i for row in rows for i in row)
    order = {
        v: i for i, v in enumerate(sorted(counts, key=lambda i: (i == -1, i < n, counts[i], i)))
    }
    basis = {}
    result = set()

    def subtract_multiple(row, other, i):
        a, b = row[i], other[i]
        return {
            k: c
            for k in row.keys() | other.keys()
            if (c := sub(mul(b, row.get(k, ZERO)), mul(a, other.get(k, ZERO)))) != ZERO
        }

    # Dropping a long or arithmetically unwieldy consequence only relaxes the solver.
    def affordable(row):
        return all(max(abs(x).bit_length() for x in q) <= 160 for q in row.values())

    for row in sorted(rows, key=len):
        while row and len(row) <= 18 and affordable(row):
            i = min(row, key=order.get)
            row = primitive(row, i)
            if i < n and len(row) <= 8:
                result.add(tuple(sorted(row.items())))
            if i not in basis:
                basis[i] = row
                break
            row = subtract_multiple(row, basis[i], i)
    for i in sorted(order, key=order.get, reverse=True):
        if i not in basis:
            continue
        row = basis[i]
        for j in sorted(row.keys() - {i}, key=order.get):
            if j not in basis or j not in row or len(row) > 12 or not affordable(row):
                continue
            row = subtract_multiple(row, basis[j], j)
            if len(row) <= 12 and i in row:
                row = primitive(row, i)
        if len(row) <= 12 and affordable(row):
            basis[i] = row
        if row and all(k < n for k in row) and len(row) <= 8:
            result.add(tuple(sorted(row.items())))
    return result


# Certified bin search in the compiled network.
@lru_cache(maxsize=3)
def native(bins):
    if bins not in GRIDS:
        raise ValueError("unsupported star-network resolution")
    fn = library(Path(__file__).parent / "network.cpp", "relations.hpp", bins=bins).network_search
    out = ctypes.POINTER(ctypes.c_int)
    fn.argtypes = (ctypes.c_char_p, ctypes.c_int, out, out)
    fn.restype = ctypes.c_int
    return fn


def _expand(mask, bins):
    if bins == 128:
        # A coarse pin can own an exact cell endpoint on just one side.
        # Expand the masks by a cell to preserve closed boundaries.
        return (mask | mask << 1 | mask >> 1) & ((1 << bins) - 1)
    stride = bins // 128
    block = (1 << stride) - 1
    expanded = 0
    while mask:
        bit = mask & -mask
        expanded |= block << ((bit.bit_length() - 1) * stride)
        mask -= bit
    return (expanded | expanded << 1 | expanded >> 1) & ((1 << bins) - 1)


def _affine(rows, nv):
    out = []
    for lo, hi, terms in rows:
        if len(terms) > 8:
            continue
        numbers = [int(lo), int(hi)]
        for v, l, h in terms:
            if not 0 <= v < nv or l > h:
                raise ValueError("invalid affine row variable or bounds")
            numbers.extend((int(v), int(l), int(h)))
        if lo > hi:
            raise ValueError("invalid affine constant bounds")
        if max(map(abs, numbers)) >= 1 << 62:
            continue
        out.append((len(terms), *numbers))
    return out
