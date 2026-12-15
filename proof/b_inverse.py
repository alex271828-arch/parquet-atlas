"""Pass B. Invert the angular reduction and count legal opening orbits.

The bases are supplied as unmarked dart arrays. One paired-decagon base
encodes all its bevel subsets. For the other bases we construct each ordinary
core explicitly, then count the subsets of its alternating contacts that
give a B face, modulo the full labelled-map group.
"""

import gzip
import io
import json
import subprocess
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, islice
from math import prod

from flint import ctx, fmpz_mat
import links
import phase
import reduction
from phase import feasible
from reduction import (
    CoreTopology,
    StarCache,
    allowed,
    base,
    contract,
    dart_actions,
    dump_maps,
    fans_of,
    insert_bevels,
    load_maps,
    restore,
    sites,
    summary,
    unsaturate,
    valid,
    variants,
    vertex_actions,
)


def fingerprint(c):
    return sha256(repr(c).encode("ascii")).hexdigest()


def paired(c):
    return any(k == 10 == c[e][0] for k, _, e in c)


def branch(c):
    k = max(c)[0]
    if k <= 6:
        return "at most six"
    return "paired decagons" if paired(c) else str(k)


def matrix(t):
    """Leave the large faces to the cap, shell or decagon test."""
    return reduction.matrix(t, omit_large=True)


def marks(t):
    """A B needs exactly one acute corner. Record the forced open and shut sites."""
    choices = set()
    for f in t.faces:
        if any(t.label[d] not in (3, 6) for d in f):
            continue
        acute = frozenset(t.vid[d] for d in f if t.label[d] == 3)
        for v in acute:
            opened = acute - {v}
            if opened.issubset(t.optional):
                choices.add((tuple(sorted(opened)), (v,) if v in t.optional else ()))
    return sorted(choices, key=lambda a: (len(a[0]) + len(a[1]), a))


def classify(c):
    t = CoreTopology(c)
    choices = marks(t)
    if not choices:
        return "no possible B"
    if not valid(t):
        return "fold conflict"
    cols, slots = matrix(t)
    old = set(range(len(cols) - len(slots)))
    if not feasible(cols, old, set()):
        return "no positive lengths"
    for plus, zero in choices:
        if not plus and not zero:
            return "kept"
        if feasible(cols, old | {slots[i] for i in plus}, {slots[i] for i in zero}):
            return "kept"
    return "no metric B"


def children(b):
    """Reopen bevels, diagonals and wheels, then check contraction."""
    assert base(b) == b and not paired(b)
    trial = {c for middle in variants(b) for c in restore(middle)}
    kept = {c for c in trial if classify(c) == "kept" and base(c) == b}
    if not kept:
        raise ValueError("Angular base without a core: " + fingerprint(b))
    return kept


def _record(path, data, verify):
    if verify:
        if path.read_bytes() != data:
            raise ValueError("Mismatch in " + path.name)
    else:
        path.write_bytes(data)


def _maps(path, data, verify):
    if verify:
        with gzip.open(path, "rt", encoding="ascii") as f:
            stored = [tuple(map(tuple, code)) for code in json.load(f)]
        if stored != sorted(data):
            raise ValueError("Mismatch in " + path.name)
    else:
        dump_maps(path, data)


def _summary(path, data, verify):
    if verify:
        if json.loads(path.read_bytes()) != data:
            raise ValueError("Mismatch in " + path.name)
    else:
        summary(path, data)


def cores(folder, workers, verify=False):
    """Take all inverse images of the unmarked bases under angular reduction."""
    from b_caps import cores as shell_bevels
    from decagon import featured

    bases = sorted(load_maps(folder / "bases.json.gz"))
    if not bases:
        raise ValueError("No contributing bases")
    ordinary = {i: b for i, b in enumerate(bases) if not paired(b)}
    direct = {i: b for i, b in enumerate(bases) if i not in ordinary}
    for b in direct.values():
        t = CoreTopology(b)
        assert base(b) == b and featured(t)
        assert {d for d, e in enumerate(t.twin) if d < e and b[d][0] == b[e][0] == 10} == set(sites(b))
    parents = {}
    with phase.pool(workers) as pool:
        for i, cs in zip(ordinary, pool.imap(children, ordinary.values()), strict=True):
            assert cs.isdisjoint(parents)
            if branch(bases[i]) == "8" and cs != shell_bevels(bases[i]):
                raise ValueError("Generic inverse and explicit octagonal bevels disagree")
            parents.update(dict.fromkeys(cs, i))
    assert set(parents.values()) == set(ordinary)
    _maps(folder / "cores.json.gz", parents, verify)
    _maps(folder / "paired.json.gz", direct.values(), verify)
    f = io.StringIO()
    print("kind", "index", "base", sep="\t", file=f)
    for j, c in enumerate(sorted(parents)):
        print("ordinary", j, parents[c], sep="\t", file=f)
    for j, i in enumerate(sorted(direct, key=direct.get)):
        print("paired", j, i, sep="\t", file=f)
    _record(folder / "parent.tsv", f.getvalue().encode("ascii"), verify)
    report = dict(
        bases=len(bases),
        ordinary=len(parents),
        paired_families=len(direct),
        by_label=Counter(map(branch, parents)),
    )
    _summary(folder / "cores.json", report, verify)
    return report


def cycles(g):
    ids = {}
    k = 0
    for v in g:
        if v in ids:
            continue
        w = v
        while w not in ids:
            ids[w] = 1 << k
            w = g[w]
        assert w == v
        k += 1
    return ids, k


def count(cubes, events, permutation):
    bit, n = cycles(permutation)

    def mask(S):
        return sum({bit[v] for v in S})

    @cache
    def union(terms, free):
        if not terms:
            return 0
        if (0, 0) in terms:
            return 1 << free
        a, b = min(terms, key=lambda ab: (ab[0] | ab[1]).bit_count())
        x = (a | b) & -(a | b)
        return union(frozenset((i & ~x, j) for i, j in terms if not j & x), free - 1) + union(
            frozenset((i, j & ~x) for i, j in terms if not i & x), free - 1
        )

    pos = [(mask(i), mask(j)) for i, j in events]
    total = 0
    for opened, closed in cubes:
        p, q = mask(opened), mask(closed)
        if p & q:
            continue
        terms = frozenset((i & ~p, j & ~q) for i, j in pos if not (p | i) & (q | j))
        total += union(terms, n - (p | q).bit_count())
    union.cache_clear()
    return total


def partition(cols, slots, blocked):
    """If the required columns cannot balance, a negative dual
    column has to enter. Otherwise split only outside their span.
    """
    permanent = [c for group in cols[: len(cols) - len(slots)] for c in group]
    upper = frozenset(slots) - blocked
    if len(upper) >= 3:
        # Find the maximal self-balancing subset of old columns.
        # Project off its span, since any signed increment there is
        # harmless after rescaling its strictly positive balance.
        Q = permanent
        rest = []
        while Q:
            live, proof = phase.solve(Q)
            if live:
                break
            reduced = []
            for c in Q:
                (rest if sum(a * b for a, b in zip(c, proof)) else reduced).append(c)
            assert len(reduced) < len(Q)
            Q = reduced
        if Q:
            A = fmpz_mat(Q)
            kernel, k = A.nullspace()
            assert A.rank() + k == A.ncols() and (A * kernel).is_zero() and kernel.rank() == k

            def project(group):
                return (
                    [[int(row[j]) for j in range(k)] for row in (fmpz_mat(group) * kernel).tolist()]
                    if group
                    else []
                )

            cols = [None] * (len(cols) - len(slots)) + [project(g) for g in cols[-len(slots) :]]
            permanent = project(rest)

    def step(yes, no, free):
        C = permanent + [c for v in sorted(yes) for c in cols[slots[v]]]
        live, proof = phase.solve(C)
        if not live:

            def negative(v):
                return any(sum(i * j for i, j in zip(c, proof)) < 0 for c in cols[slots[v]])

            needs = sorted(v for v in free if negative(v))
            for v in needs:
                free = free - {v}
                yield from step(yes | {v}, no, free)
                no = no | {v}
            return
        if free:
            more = [(v, c) for v in sorted(free) for c in cols[slots[v]]]
            M = fmpz_mat(C + [c for v, c in more]).transpose()
            E, den, r = M.rref()
            if r and not any(E[r - 1, j] for j in range(len(C))):
                v = next(v for j, (v, _) in enumerate(more, len(C)) if E[r - 1, j])
                yield from step(yes | {v}, no, free - {v})
                yield from step(yes, no | {v}, free - {v})
                return
        yield yes, no

    return list(step(frozenset(), blocked, upper))


def opening_count(t, cols, slots, eligible):
    blocked = frozenset(t.optional) - eligible
    cubes = partition(cols, slots, blocked)
    events = marks(t)
    fixed = []
    for g in vertex_actions(t):
        assert {g[v] for v in blocked} == blocked
        fixed.append(count(cubes, events, g))
    m, r = divmod(sum(fixed), len(fixed))
    assert not r and m > 0
    return dict(
        types=m,
        group=len(fixed),
        cubes=len(cubes),
        fixed=sorted(fixed),
        eligible=len(eligible),
    )


def partitions(n):
    """Enumerate set partitions of n labelled vertices in canonical block order."""
    if not n:
        yield ()
        return
    for blocks in partitions(n - 1):
        for j, block in enumerate(blocks):
            yield blocks[:j] + (block + (n - 1,),) + blocks[j + 1 :]
        yield blocks + ((n - 1,),)


@cache
def ordered_acyclic(sizes):
    """Count acyclic condensations for labelled components of the given sizes."""
    if not sizes:
        return 1
    value = 0
    # Inclusion–exclusion over simultaneous sinks, with inbound arcs independent.
    for mask in range(1, 1 << len(sizes)):
        rest = tuple(s for j, s in enumerate(sizes) if not (mask >> j) & 1)
        incoming = sum(rest) * (sum(sizes) - sum(rest))
        sign = 1 if mask.bit_count() % 2 else -1
        value += sign * (1 << incoming) * ordered_acyclic(rest)
    return value


@cache
def strong(n):
    """Subtract digraphs with a nontrivial decomposition into strong components."""
    value = 1 << (n * (n - 1))
    for blocks in partitions(n):
        if len(blocks) > 1:
            sizes = tuple(sorted(map(len, blocks)))
            value -= prod(strong(s) for s in sizes) * ordered_acyclic(sizes)
    return value


def circulation_count(n):
    # Each weak component has to be strongly connected.
    return sum(prod(strong(len(block)) for block in blocks) for blocks in partitions(n))


def compose(a, b):
    return tuple(a[j] for j in b)


def conjugacies(group):
    remaining = set(group)
    result = []
    while remaining:
        p = min(remaining)
        conjugates = {compose(compose(q, p), tuple(q.index(i) for i in range(len(q)))) for q in group}
        assert conjugates <= remaining
        remaining -= conjugates
        cycles = []
        seen = set()
        for j in range(len(p)):
            if j in seen:
                continue
            mask = 0
            while j not in seen:
                seen.add(j)
                mask |= 1 << j
                j = p[j]
            cycles.append(mask)
        result.append((len(conjugates), cycles))
    return result


def circulation(mask, arcs):
    """The support of a positive flow has symmetric directed reachability."""
    reach = [1 << i for i in range(6)]
    while mask:
        bit = mask & -mask
        mask ^= bit
        i, j = arcs[bit.bit_length() - 1]
        reach[i] |= 1 << j
    for k in range(6):
        for i in range(6):
            if reach[i] & (1 << k):
                reach[i] |= reach[k]
    return all(((reach[i] >> j) & 1) == ((reach[j] >> i) & 1) for i in range(6) for j in range(i))


def no_pentagon(triangles, arcs):
    """Count admissible supports for which no original triangle turns into B."""
    by_last = [[] for _ in range(30)]
    for triangle in triangles:
        by_last[triangle.bit_length() - 1].append(triangle)

    def visit(i, mask):
        if any((mask & t).bit_count() == 2 for t in by_last[i]):
            return 0
        if i == 29:
            return int(circulation(mask, arcs))
        return visit(i + 1, mask) + visit(i + 1, mask | (1 << (i + 1)))

    return visit(0, 0) + visit(0, 1)


def fixed_for_class(cycles, triangles, arcs):
    if len(cycles) == 30:
        total = circulation_count(6)
        return total, total - no_pentagon(triangles, arcs)
    total = suitable = 0
    options = [0]
    for cycle in cycles:
        options += [m | cycle for m in options]
    for mask in options:
        if circulation(mask, arcs):
            total += 1
            suitable += any((mask & t).bit_count() == 2 for t in triangles)
    return total, suitable


def big_circulation(t, cols, slots, eligible):
    """The 30-contact core. Identify the projected cut columns with the
    signed arcs of a directed K6, then count invariant circulation supports.
    The rank tests below certify this identification on the supplied map.
    """
    assert len(eligible) == len(slots) == len(t.stars) == 30
    assert sorted(map(len, t.faces)) == [3] * 20 + [5] * 12 and set(t.label) == {3, 5}
    pentagons = [{t.vid[d] for d in f} for f in t.faces if len(f) == 5]
    ends = {v: tuple(i for i, p in enumerate(pentagons) if v in p) for v in slots}
    assert all(len(a) == 2 for a in ends.values()) and len(set(ends.values())) == 30
    order = sorted(slots, key=ends.get)
    index = {v: i for i, v in enumerate(order)}
    triangles = [sum(1 << index[t.vid[d]] for d in f) for f in t.faces if len(f) == 3]
    group = [tuple(index[g[v]] for v in order) for g in vertex_actions(t)]
    assert len(set(group)) == len(group)
    # Each selected vertex is incident with two triangles and two pentagons.
    # The kernel of the face-vertex incidence table proposes five independent
    # coordinate differences, one for each nonzero vertex of a simplex.
    faces = [{t.vid[d] for d in f} for f in t.faces]
    incidence = fmpz_mat([[int(v in f) for v in order] for f in faces])
    K, n = incidence.nullspace()
    assert n == 5 and (incidence * K).is_zero()
    rows = [tuple(int(x) for x in r[:n]) for r in K.tolist()]
    roots = set(rows)

    def difference(a, b):
        return tuple(x - y for x, y in zip(a, b))

    simplex = next(
        c
        for c in combinations(sorted(roots), n)
        if all(difference(a, b) in roots for a, b in combinations(c, 2))
    )
    assert fmpz_mat(simplex).rank() == 5
    simplex = ((0,) * n,) + simplex
    lookup = {
        difference(a, b): (i, j) for i, a in enumerate(simplex) for j, b in enumerate(simplex) if i != j
    }
    assert len(lookup) == 30 and set(lookup) == roots
    arcs = [lookup[row] for row in rows]
    # Q(t) is represented by two columns per side. Projection leaves
    # two independent copies of incidence on the directed edges of K6.
    A = fmpz_mat([c for g in cols[:-30] for c in g])
    assert not any(map(sum, A.transpose().tolist()))
    N, k = A.nullspace()
    assert A.rank() + k == A.ncols() and (A * N).is_zero() and N.rank() == k
    E = fmpz_mat([c for v in order for c in cols[slots[v]]]) * N
    H = fmpz_mat(
        [
            [int(r == q) * ((u == j) - (v == j)) for j in range(6) for q in (0, 1)]
            for u, v in arcs
            for r in (0, 1)
        ]
    )
    assert E.rank() == H.rank() == 10
    assert fmpz_mat([a + b for a, b in zip(E.tolist(), H.tolist())]).rank() == 10
    fixed = []
    for size, cycles in conjugacies(group):
        f = fixed_for_class(cycles, triangles, arcs)[1]
        fixed.extend([f] * size)
    m, r = divmod(sum(fixed), len(group))
    assert r == 0 and len(fixed) == len(group)
    return dict(
        group=len(fixed),
        fixed=sorted(fixed),
        eligible=30,
        types=m,
        cubes=0,
        method="circulations",
    )


def _witness_batch(task):
    """Derive exact fan witnesses for the small cores or verify saved ones."""
    from screening import _interval

    binary, cases = task
    cache = StarCache()
    rows = []
    with subprocess.Popen(
        [binary, "--links"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
        encoding="ascii",
    ) as proc:
        for c, saved in cases:
            t = CoreTopology(c)
            fans, n = fans_of(t)
            if saved is None:
                guess = cache.predict(fans, n)
                if guess is None:
                    seed = _interval(proc, fans, n)
                    if seed is None:
                        raise ValueError("No admissible link for " + fingerprint(c))
                    guess = cache.solve(fans, seed)
                cert, flat = guess
                if flat:
                    raise ValueError("Flat link on " + fingerprint(c))
            else:
                if len(saved) != 3 or saved[:2] != [fingerprint(c), "strict"]:
                    raise ValueError("Mismatched small-core certificate")
                cert = saved[2]
            if links.verify(fans, n, cert):
                raise ValueError("Strict fan required")
            rows.append([fingerprint(c), "strict", cert])
        proc.stdin.close()
        if proc.wait() or proc.stdout.read():
            raise RuntimeError("Unexpected --links termination or output")
    return rows


def witnesses(folder, ordinary, pool, binary, verify):
    small = [c for c in ordinary if max(c)[0] <= 6]
    if not verify:
        folder.mkdir(parents=True, exist_ok=True)
    path = folder / "proofs.jsonl.gz"
    if verify:
        with gzip.open(path, "rt", encoding="ascii") as f:
            saved = [json.loads(line) for line in f]
        if not all(isinstance(row, list) for row in saved):
            raise ValueError("Invalid certificate")
    else:
        saved = [None] * len(small)
    cases = list(zip(small, saved, strict=True))
    tasks = [(binary, cases[i : i + 64]) for i in range(0, len(cases), 64)]
    rows = [row for batch in pool.imap(_witness_batch, tasks) for row in batch]
    if not verify:
        with (
            path.open("wb") as f,
            gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as stream,
        ):
            for row in rows:
                stream.write(
                    (json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")
                )
    _summary(
        folder / "certified.json",
        dict(input=len(small), outcomes={"strict": len(rows)}),
        verify,
    )
    return {c: row[2] for c, row in zip(small, rows, strict=True)}


def geometry(c, certificate):
    """The equations and all sites allowed to open on this core."""
    t = CoreTopology(c)
    k = max(t.label)
    if k <= 6:
        # Certificate has already passed the strict link test in witnesses.
        eligible = allowed(t, certificate)
    elif k == 10:
        from decagon import full, solve

        folds, pending = solve(t)
        assert not pending and len(folds) == len(c)
        return t, full(t), frozenset(t.optional)
    elif k == 8:
        # Independent bevels of the octagonal shells have no 3535 contacts.
        assert 5 not in t.label and not t.optional and marks(t)
        return t, None, frozenset()
    else:
        # The cap model verifies the fan. The last face closes by cancellation.
        assert k in (12, 20) and [len(f) for f in t.faces if len(f) > 6] == [k]
        eligible = frozenset(t.optional)
    return t, matrix(t), eligible


def count_one(task):
    c, cert = task
    with ctx.workprec(192):
        t, equations, eligible = geometry(c, cert)
        if equations is None:
            return dict(types=1, eligible=0)
        routine = big_circulation if len(t.optional) == 30 else opening_count
        return routine(t, *equations, eligible)


def bevel_count(c):
    from decagon import certify

    with ctx.workprec(192):
        return certify(c)


def develop(folder, workers, binary, verify=False):
    """Recompute every orbit size. A positive result for every row is required."""
    ordinary = sorted(load_maps(folder / "cores.json.gz"))
    paired = sorted(load_maps(folder / "paired.json.gz"))
    with phase.pool(workers) as pool:
        certs = witnesses(folder / "links", ordinary, pool, binary, verify)
        print(f"Verified {len(certs):,} strict small-core fans", flush=True)
        answers = pool.map(count_one, [(c, certs.get(c)) for c in ordinary], chunksize=6)
        families = pool.map(bevel_count, paired, chunksize=2)
    totals = Counter()
    f = io.StringIO()
    print("kind", "index", "types", "sha256", sep="\t", file=f)
    for kind, codes, results in [
        ("ordinary", ordinary, answers),
        ("paired", paired, families),
    ]:
        for i, (c, r) in enumerate(zip(codes, results, strict=True)):
            assert r["types"] > 0
            if "fixed" in r:
                assert len(r["fixed"]) == r["group"]
                assert (
                    sum(q if kind == "ordinary" else q[2] for q in r["fixed"])
                    == r["types"] * r["group"]
                )
            totals[branch(c)] += r["types"]
            print(kind, i, r["types"], fingerprint(c), sep="\t", file=f)
    _record(folder / "counts.tsv", f.getvalue().encode("ascii"), verify)
    _record(
        folder / "orbits.json",
        (json.dumps(dict(ordinary=answers, paired=families)) + "\n").encode("ascii"),
        verify,
    )
    report = dict(
        ordinary=sum(r["types"] for r in answers),
        decorated=sum(r["types"] for r in families),
        types=sum(totals.values()),
        by_label=totals,
    )
    _summary(folder / "total.json", report, verify)
    return report


# Optional materialization from finished records. None of these routines is
# used by the enumeration or by replay.


def _choices(sites, group):
    sites = sorted(sites)
    for size in range(len(sites) + 1):
        for s in combinations(sites, size):
            if all(s <= tuple(sorted(g[v] for v in s)) for g in group):
                yield set(s)


def _examples(folder, c, decorated):
    t = CoreTopology(c)
    if decorated:
        from decagon import possible

        edges = sites(c)
        ends = {t.vid[h]: d for d in edges for h in (d, t.twin[d])}
        a, q = possible(t, ends)
        group = [{d: ends[t.vid[g[d]]] for d in edges} for g in dart_actions(t)]
        for chosen in _choices(edges, group):
            if any(sum(d in chosen for d in ids) == goal for ids, goal in a + q):
                child = insert_bevels(c, sorted(chosen))
                assert base(child) == c and contract(child) == (child, 0)
                yield child
        return
    cert = None
    if max(t.label) <= 6:
        digest = fingerprint(c)
        with gzip.open(folder / "links" / "proofs.jsonl.gz", "rt", encoding="ascii") as f:
            cert = next(
                data for key, status, data in map(json.loads, f) if key == digest and status == "strict"
            )
        assert not links.verify(*fans_of(t), cert)
    _, equations, eligible = geometry(c, cert)
    if not eligible:
        yield c
        return
    pairs = {s[0]: tuple(d for d in s if t.label[d] == 3) for s in t.stars if s[0] in eligible}
    support = phase.balance(*equations)
    events = [(set(a), set(b)) for a, b in marks(t)]
    for chosen in _choices(eligible, list(vertex_actions(t))):
        if not any(a <= chosen and not b & chosen for a, b in events):
            continue
        if support(chosen):
            child = unsaturate(c, [pairs[v] for v in chosen])
            assert contract(child) == (c, len(chosen))
            yield child


def examples(folder, index, paired=False, limit=1):
    """Materialize up to limit distinct maps of one core or paired family."""
    if limit <= 0:
        raise ValueError("Positive limit required")
    data = sorted(load_maps(folder / ("paired.json.gz" if paired else "cores.json.gz")))
    if not 0 <= index < len(data):
        raise IndexError(index)
    with ctx.workprec(192):
        result = list(islice(_examples(folder, data[index], paired), limit))
        assert result and len(result) == len(set(result))
        assert all(any(not plus for plus, _ in marks(CoreTopology(q))) for q in result)
    return result
