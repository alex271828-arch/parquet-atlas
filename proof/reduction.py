"""Reduce and develop unmarked angular maps.

Canonical parents successively fuse pairs, remove wheels and suppress
rectangular bevels. The inverse works in reverse order. Only a core with
a strictly verified fan and at least one feasible opening contributes.
"""

import csv
import gzip
import io
import json
import os
import subprocess
from collections import Counter, deque
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from multiprocessing import get_context
from pathlib import Path

import links
import maps
import phase
from flint.types._gr import gr_real_qqbar_ctx, gr_complex_qqbar_ctx
from links import StarCache
from phase import feasible

if not __debug__:
    raise RuntimeError("Run the exact reductions with assertions enabled")


def dump_maps(path, maps):
    """Canonical order, independent of worker completion times."""
    with path.open("wb") as out:
        with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as stream:
            stream.write(json.dumps(sorted(maps), separators=(",", ":")).encode("ascii"))


def load_maps(path):
    with gzip.open(path, "rt", encoding="utf-8") as source:
        items = json.load(source)
    values = {tuple(map(tuple, m)) for m in items}
    if len(items) != len(values):
        raise ValueError(f"Duplicate unmarked map in {path.name}")
    return values


def summary(path, table):
    path.write_bytes((json.dumps(table, indent=2, sort_keys=True) + "\n").encode("utf-8"))


def _cycles(permutation):
    if sorted(permutation) != list(range(len(permutation))):
        raise ValueError("Invalid dart permutation")
    left = set(range(len(permutation)))
    out = []
    while left:
        d = min(left)
        orbit = []
        while d in left:
            left.remove(d)
            orbit.append(d)
            d = permutation[d]
        out.append(tuple(orbit))
    return out


class CoreTopology:
    def __init__(self, core):
        if not core or any(len(row) != 3 or any(type(x) is not int for x in row) for row in core):
            raise ValueError("Expected integer (label, next, opposite) triples")
        self.label, self.follow, self.twin = (list(v) for v in zip(*core))
        self.faces = _cycles(self.follow)
        D = range(len(core))
        if any(
            self.twin[d] not in D or self.twin[d] == d or self.twin[self.twin[d]] != d for d in D
        ):
            raise ValueError("Invalid opposite darts")
        if any(k < 3 for k in self.label):
            raise ValueError("A face angle label must be at least three")
        connected = {0}
        pending = [0]
        while pending:
            d = pending.pop()
            for neighbor in (self.twin[d], self.follow[d]):
                if neighbor not in connected:
                    connected.add(neighbor)
                    pending.append(neighbor)
        if len(connected) != len(core):
            raise ValueError("Disconnected face map")
        self.stars = _cycles([self.follow[self.twin[d]] for d in D])
        if len(self.stars) - len(core) // 2 + len(self.faces) != 2:
            raise ValueError("Expected a spherical face map")
        self.fid = {d: i for i, face in enumerate(self.faces) for d in face}
        self.vid = {d: star[0] for star in self.stars for d in star}
        self.prev = {j: i for i, j in enumerate(self.follow)}
        self.optional = {}
        self.pentagons = set()
        for i, face in enumerate(self.faces):
            w = [self.label[d] for d in face]
            if len({self.vid[d] for d in face}) != len(face):
                raise ValueError("Face has repeated vertex")
            if not (
                (len(set(w)) == 1 and len(w) == w[0])
                or (set(w) <= {3, 6} and sum(Fraction(1, k) for k in w) == 1)
            ):
                raise ValueError(f"Invalid residual face {w}")
            if w == [5] * 5:
                self.pentagons.add(i)
        for star in self.stars:
            v = star[0]
            word = tuple(self.label[d] for d in star)
            if len(word) < 3 or sum(Fraction(k - 2, k) for k in word) >= 2:
                raise ValueError("Expected a genuine positive-curvature vertex")
            if word in ((3, 5, 3, 5), (5, 3, 5, 3)):
                sides = tuple(sorted(self.fid[d] for d in star if self.label[d] == 5))
                if len(set(sides)) != 2:
                    raise ValueError("Repeated pentagon in Q star")
                self.optional[v] = ((v, sides[0]), (v, sides[1]))


def has_z(t):
    return any(
        len(f) == 4 and any(t.label[d] == t.label[t.follow[d]] == 3 for d in f) for f in t.faces
    )


def five(t):
    return all(len(f) <= 4 or (len(f) == 5 and t.label[f[0]] == 5) for f in t.faces)


def fans_of(t):
    ids = {d: j for j, d in enumerate(d for d in range(len(t.twin)) if d < t.twin[d])}
    fans = [
        ("".join(str(t.label[d]) for d in s[1:] + s[:1]), [ids[min(d, t.twin[d])] for d in s])
        for s in t.stars
    ]
    return fans, len(ids)


def dart_actions(t):
    """All oriented and reflected automorphisms of the labelled dart map."""
    opposite = t.twin
    rev = [t.follow[opposite[t.prev[d]]] for d in range(len(opposite))]
    for nxt, across in [(t.follow, opposite), (t.prev, rev)]:
        for root in range(len(opposite)):
            mapping = {0: root}
            queue = [0]
            for d in queue:
                j = mapping[d]
                if t.label[d] != t.label[j]:
                    break
                compatible = True
                for a, b in ((t.follow[d], nxt[j]), (opposite[d], across[j])):
                    if a in mapping and mapping[a] != b:
                        compatible = False
                        break
                    if a not in mapping:
                        mapping[a] = b
                        queue.append(a)
                if not compatible:
                    break
            else:
                assert len(set(mapping.values())) == len(opposite)
                yield mapping


def vertex_actions(t):
    for mapping in dart_actions(t):
        yield {v: t.vid[mapping[v]] for v in t.optional}


# Local propagation uses the scaled interior dihedral cosine. These
# algebraic comparisons include both equality and strict inequalities.
REAL = gr_real_qqbar_ctx.new()
COMPLEX = gr_complex_qqbar_ctx.new()


@cache
def c(k):
    # The sector angle is pi - 2*pi/k.
    return -REAL((COMPLEX(-1) ** (COMPLEX(2) / k)).real)


@cache
def tri(a, b, d):
    return c(d) - c(a) * c(b)


def across(a, b, h, d, y):
    """Known pivot between a and b. Return all four scaled folds."""
    p = a * b + y
    z = 1 - p * p
    u = z - a * a - b * b + 2 * a * b * p
    v = z - d * d - h * h + 2 * d * h * p
    if any(REAL.cmp(g, 0) <= 0 for g in (z, u, v)):
        return None
    q = (a * d + b * h - p * (a * h + b * d) - (u * v).sqrt()) / z
    return y, q - b * h, p - h * d, q - d * a


def valid(t):
    key = lambda d: min(d, t.twin[d])
    todo = deque()
    quads = {}
    for s in t.stars:
        if len(s) == 3:
            for i, d in enumerate(s):
                todo.append((key(d), tri(t.label[d], t.label[s[(i + 1) % 3]], t.label[s[i - 1]])))
        if len(s) == 4:
            for j, d in enumerate(s):
                quads.setdefault(key(d), []).append((s, j))
    known = {}
    used = set()
    while todo:
        i, val = todo.popleft()
        if i in known:
            if known[i] != val:
                return False
            continue
        known[i] = val
        for s, j in quads.get(i, ()):
            if s in used:
                continue
            used.add(s)
            f = s[j:] + s[:j]
            ans = across(*(c(t.label[d]) for d in f), val)
            if ans is None:
                return False
            todo.extend((key(d), p) for d, p in zip(f[1:], ans[1:]))
    return True


def canonical(labels, following, opposite):
    """Canonical oriented or reflected dart map, allowing parallel edges in a core."""
    previous = [0] * len(labels)
    for d, s in enumerate(following):
        previous[s] = d
    reflected_opposite = [following[opposite[previous[d]]] for d in range(len(labels))]
    minimum = min(labels)
    roots = [i for i, label in enumerate(labels) if label == minimum]
    best = None
    for successor, twin in ((following, opposite), (previous, reflected_opposite)):
        for d in roots:
            best = maps._traverse(labels, successor, twin, d, best)
    return best


def contract(code, *, third_angles=(5,)):
    """Contract disjoint 6--6 pairs with an allowed third angle at each end."""
    labels, following, opposite = map(list, zip(*code))
    ordinary = set()
    allowed = {tuple(sorted((a, 6, 6))) for a in third_angles}
    for i in range(len(labels)):
        orbit = [i]
        d = following[opposite[i]]
        while d != i:
            orbit.append(d)
            d = following[opposite[d]]
        if tuple(sorted(labels[j] for j in orbit)) in allowed:
            ordinary.add(i)
    drop = {
        i
        for i, t in enumerate(opposite)
        if i in ordinary
        and t in ordinary
        and labels[i] == labels[following[i]] == labels[t] == labels[following[t]] == 6
    }
    assert all(opposite[i] in drop and following[i] not in drop for i in drop)
    merged = {following[i] for i in drop}
    surviving = [i for i in range(len(labels)) if i not in drop]
    index = {d: j for j, d in enumerate(surviving)}
    reduced_labels = [3 if i in merged else labels[i] for i in surviving]
    reduced_succ = [
        index[following[following[i]] if following[i] in drop else following[i]]
        for i in surviving
    ]
    reduced_twin = [index[opposite[i]] for i in surviving]
    core = canonical(reduced_labels, reduced_succ, reduced_twin)
    old_prev = {j: i for i, j in enumerate(reduced_succ)}
    for i in sorted(drop):
        if i < opposite[i]:
            pair = (index[following[i]], index[following[opposite[i]]])
            new = len(reduced_labels)
            for offset, vertex_dart in enumerate(pair):
                assert reduced_labels[vertex_dart] == 3
                reduced_labels[vertex_dart] = 6
                reduced_labels.append(6)
                reduced_succ[old_prev[vertex_dart]] = new + offset
                reduced_succ.append(vertex_dart)
                reduced_twin.append(new + 1 - offset)
    assert canonical(reduced_labels, reduced_succ, reduced_twin) == tuple(map(tuple, code))
    return core, len(drop) // 2


def fuse(code):
    """Input is a canonical angle-labelled map, in (corner,next,twin) form."""
    return contract(code, third_angles=(3, 4, 5))[0]


def face_topology(code):
    a, n, o = zip(*code)
    fs = _cycles(n)
    vs = _cycles([n[o[s]] for s in range(len(n))])
    vertex = {d: i for i, v in enumerate(vs) for d in v}
    face = {d: i for i, f in enumerate(fs) for d in f}
    return a, n, o, fs, vs, vertex, face


def compact(labels, n, o, discard):
    old = [i for i in range(len(n)) if i not in discard]
    pos = {d: i for i, d in enumerate(old)}
    return tuple((labels[d], pos[n[d]], pos[o[d]]) for d in old), pos


def remove_bevel(code, face, start):
    a, n, o = map(list, zip(*code))
    x, y, z, w = face[start:] + face[:start]
    left, right = o[y], o[w]
    ends = (o[x], o[z])
    for d in ends:
        n[n.index(d)] = n[d]
        a[n[d]] = 3
    o[left], o[right] = right, left
    raw, pos = compact(a, n, o, set(face) | set(ends))
    return raw, [pos[left]]


def sites(code):
    a, n, o, fs, vs, v, f = face_topology(code)
    return [
        d
        for d, e in enumerate(o)
        if d < e
        and a[d] == a[e]
        and a[d] in (5, 8, 10)
        and all(sorted(a[q] for q in vs[v[j]]) == [3, a[d], a[d]] for j in (d, e))
    ]


def suppress(code):
    changed = False
    while True:
        a, n, o, fs, vs, v, f = face_topology(code)

        def first():
            for face in fs:
                if a[face[0]] != 4 or any(len(vs[v[d]]) != 3 for d in face):
                    continue
                for j in range(2):
                    x, y, z, w = face[j:] + face[:j]
                    if (
                        a[o[y]] == a[o[w]]
                        and a[o[y]] in (5, 8, 10)
                        and all(a[o[d]] == a[n[o[d]]] == 6 for d in (x, z))
                    ):
                        return face, j

        hit = first()
        if not hit:
            return canonical(a, n, o) if changed else code
        code = remove_bevel(code, *hit)[0]
        changed = True


def insert_bevels(code, subset):
    # Preserve all original dart IDs until the last of the independent bevels.
    if not subset:
        return code
    a, n, o = map(list, zip(*code))
    for d in subset:
        e = o[d]
        g, h = n[o[n[d]]], n[o[n[e]]]
        assert a[g] == a[h] == 3
        x, y, z, w, u, v = range(len(n), len(n) + 6)
        for c, i in ((g, u), (h, v)):
            n[n.index(c)] = i
            a[c] = 6
        n.extend((y, z, w, x, g, h))
        a.extend((4, 4, 4, 4, 6, 6))
        o[d], o[e] = y, w
        o.extend((u, d, v, e, x, z))
    return canonical(a, n, o)


def variants(code):
    available = sites(code)
    return {
        insert_bevels(code, s)
        for k in range(len(available) + 1)
        for s in combinations(available, k)
    }


def wheels(t):
    """P has five corners of kind 566 or alternating 3535."""
    ok = set(t.optional)
    for s in t.stars:
        if sorted(t.label[d] for d in s) == [5, 6, 6]:
            ok.add(s[0])
    return [i for i in sorted(t.pentagons) if all(t.vid[d] in ok for d in t.faces[i])]


def tips(t):
    return [s[0] for s in t.stars if len(s) == 5 and all(t.label[d] == 3 for d in s)]


def polygons_code(polygons):
    return maps.canonical([tuple(zip(ring, word, strict=True)) for ring, word in polygons])


def remove_wheels(code):
    """Each removed wheel restores a degree-five apex.

    An old contact with a retained wheel edge has to be split
    before removal, restoring the two adjacent obtuse sectors.
    """
    t = CoreTopology(code)
    selected = set(wheels(t))
    if not selected:
        return code
    degrees = {s[0]: len(s) for s in t.stars}
    caps = Counter(t.vid[d] for i in selected for d in t.faces[i])
    polygons = []
    for i, face in enumerate(t.faces):
        if i in selected:
            continue
        ring, word = [], []
        for d in face:
            v = t.vid[d]
            neighbor = t.fid[t.twin[d]]
            if v not in caps or (caps[v] == 1 and degrees[v] == 4):
                ring.append(v)
                adjacent = neighbor in selected or t.fid[t.twin[t.prev[d]]] in selected
                word.append(6 if v in caps and adjacent else t.label[d])
            if neighbor in selected:
                ring.append(-1 - neighbor)
                word.append(3)
        polygons.append((ring, word))
    result = polygons_code(polygons)
    assert not wheels(CoreTopology(result))
    return result


def base(c):
    return suppress(remove_wheels(fuse(c)))


def insert_wheels(code, chosen):
    """Clip all chosen apices with permanent rays still positive.

    The subsequent pair contraction accounts for contacts between
    adjacent cuts or between a cut and an existing 566 corner.
    """
    if not chosen:
        return code
    t = CoreTopology(code)
    polygons = []
    for f in t.faces:
        ring, word = [], []
        for j, d in enumerate(f):
            p = t.vid[d]
            if p in chosen:
                assert t.label[d] == 3
                ring.extend(((p, t.vid[f[j - 1]]), (p, t.vid[t.follow[d]])))
                word.extend((6, 6))
            else:
                ring.append(p)
                word.append(t.label[d])
        polygons.append((ring, word))
    for s in t.stars:
        p = s[0]
        if p in chosen:
            assert len(s) == 5
            polygons.append(([(p, t.vid[t.twin[d]]) for d in s], [5] * 5))
    return contract(polygons_code(polygons))[0]


def unsaturate(code, marked):
    if not marked:
        return code
    t = CoreTopology(code)
    sites = {t.vid[p]: (p, q) for p, q in marked}
    assert len(sites) == len(marked)
    ends = {}
    for s in t.stars:
        if s[0] not in sites:
            for d in s:
                ends[d] = [s[0]]
            continue
        split = sites[s[0]]
        assert len(s) == 4 and all(d in s and t.label[d] == 3 for d in split)
        for j, d in enumerate(s):
            if d not in split:
                ends[d] = [d]
            else:
                assert s[j - 1] not in split and s[(j + 1) % 4] not in split
                ends[d] = [s[j - 1], s[(j + 1) % 4]]
    polygons = []
    for f in t.faces:
        ring = []
        word = []
        for d in f:
            ring.extend(ends[d])
            word.extend([6, 6] if len(ends[d]) == 2 else [t.label[d]])
        polygons.append((ring, word))
    return polygons_code(polygons)


def restore(b):
    t = CoreTopology(b)
    pairs = []
    for s in t.stars:
        if len(s) == 4:
            choices = [
                (s[i], s[i + 2])
                for i in range(2)
                if t.label[s[i]] == t.label[s[i + 2]] == 3
                and t.label[s[i - 1]] == t.label[s[i + 1]] in (3, 4)
            ]
            if choices:
                pairs.append([None] + choices)
    cands = set()
    for selection in product(*pairs):
        u = unsaturate(b, [p for p in selection if p])
        lifted = CoreTopology(u) if pairs else t
        r = tips(lifted)
        # Isomorphic sets of restored tips give isomorphic inverse images.
        # A representative is least under all symmetries of the current map.
        actions = [{v: lifted.vid[g[v]] for v in r} for g in dart_actions(lifted)] if r else []
        for size in range(len(r) + 1):
            for subset in combinations(r, size):
                if all(subset <= tuple(sorted(g[v] for v in subset)) for g in actions):
                    cands.add(insert_wheels(u, subset))
    return cands


def invert(b):
    # A 3535 opening can only lengthen the words of the two banks.
    assert base(b) == b and five(CoreTopology(b))
    return {c for m in variants(b) for c in restore(m) if five(CoreTopology(c))}


def triangles(t):
    return {
        s[0]: tuple(d for d in s if t.label[d] == 3)
        for s in t.stars
        if s[0] in t.optional and all(len(t.faces[t.fid[d]]) == 3 for d in s if t.label[d] == 3)
    }


def matrix(t, *, omit_large=False):
    """Apply a shared cut to both 3 sectors of each optional opening."""
    old = {d: i for i, d in enumerate(d for d, g in enumerate(t.twin) if d < g)}
    slots = {v: j + len(old) for j, v in enumerate(t.optional)}
    cut = {d: slots[t.vid[d]] for d, a in enumerate(t.label) if a == 3 and t.vid[d] in slots}
    return phase.equations(t, old, cut, [], len(old) + len(slots), omit_large=omit_large), slots


def preliminary(c):
    t = CoreTopology(c)
    pairs = triangles(t)
    if not valid(t):
        return "fold"
    cols, slots = matrix(t)
    required = set(range(len(cols) - len(slots)))
    forbidden = {slots[i] for i in slots if i not in pairs}
    if not feasible(cols, required, forbidden):
        return "no lengths"
    return "possible"


def allowed(t, cert):
    # Only called for verified strict certificates.
    fans, n = fans_of(t)
    if not t.optional:
        return frozenset()
    h = links.P(cert["polynomial"])
    a, b = (links.Q(int(x), 10**70) for x in cert["interval"])
    c, *y = [links.P(v[:-1]) / links.Q(v[-1]) for v in cert["values"]]
    assert len(y) == n
    blocked = set()
    for s, (_, rays) in zip(t.stars, fans, strict=True):
        if s[0] in t.optional:
            for e in rays:
                delta = (4 * y[e] - 2 + c) % h
                if delta:
                    assert links.interval_sign(delta, a, b) in (-1, 1)
                    blocked.add(s[0])
                    break
    return frozenset(t.optional) - blocked


def _fan(t, cache, proc, recorded):
    """Return the exact fan certificate, a proved flat seam or an interval exclusion."""
    from screening import _interval, model

    fans, n = fans_of(t)
    if recorded is None:
        proposal = cache.predict(fans, n)
        if proposal is None and 6 not in t.label:
            try:
                proposal = model(t)
            except (ValueError, AssertionError, ArithmeticError, StopIteration):
                pass
        if proposal is None:
            seed = _interval(proc, fans, n)
            if seed is None:
                return "interval", None
            proposal = cache.solve(fans, seed)
        cert, flat = proposal
        tag = "flat" if flat else "strict"
    else:
        tag, cert = recorded
        if tag == "interval":
            if cert is not None or _interval(proc, fans, n) is not None:
                raise ValueError("Interval exclusion failed")
            return tag, None
    if tag not in ("flat", "strict") or bool(links.verify(fans, n, cert)) != (tag == "flat"):
        raise ArithmeticError("Unverified fan")
    return tag, cert


def _batch(task):
    """The cache is local to a fixed batch, independent of worker scheduling."""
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
            digest = sha256(repr(c).encode("ascii")).hexdigest()
            if saved is not None and (len(saved) != 3 or saved[0] != digest):
                raise ValueError("Wrong core certificate index")
            tag, cert = _fan(t, cache, proc, saved[1:] if saved is not None else None)
            children = expand(c, t, cert) if tag == "strict" else None
            rows.append(([digest, tag, cert], children))
        proc.stdin.close()
        if proc.wait() or proc.stdout.read():
            raise RuntimeError("Unexpected --links worker termination or output")
    return rows


def expand(c, t, cert):
    """Traverse pairwise disjoint eligible cuts modulo the full map group."""
    eligible = allowed(t, cert)
    pairs = {v: p for v, p in triangles(t).items() if v in eligible}
    faces = {v: {t.fid[d] for d in p} for v, p in pairs.items()}
    group = list(vertex_actions(t))
    accept = phase.balance(*matrix(t))

    def visit(free, selected):
        if all(selected <= tuple(sorted(g[v] for v in selected)) for g in group) and accept(
            selected
        ):
            q = unsaturate(c, [pairs[v] for v in selected])
            assert contract(q) == (c, len(selected))
            yield q
        for j, v in enumerate(free):
            rest = [w for w in free[j + 1 :] if not faces[v] & faces[w]]
            yield from visit(rest, selected + (v,))

    data = list(visit(sorted(pairs), ()))
    assert len(data) == len(set(data))
    return data


def classify(t):
    if has_z(t):
        return "Z"
    if 5 in t.label:
        return "5"
    if 6 in t.label:
        return "A"
    if 4 in t.label:
        return "4"
    return "3"


def _run(recognition_path, out, workers, binary, replay):
    """Require a checked map in each retained base's inverse image.

    Exceptions abort the run. Search all candidates and reject only by
    certified mathematical tests. The output lists include standard types.
    """
    for name in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[name] = "1"
    inputs = sorted(load_maps(recognition_path / "bases.json.gz"))
    if not inputs or workers < 1:
        raise ValueError("Positive base and worker counts required")
    certificate_file = out / "core-certificates.jsonl.gz"
    with get_context("spawn").Pool(workers) as pool:
        trials = {}
        for b, variants in zip(inputs, pool.imap(invert, inputs), strict=True):
            for c in variants:
                assert trials.setdefault(c, b) == b
        print(f"{len(inputs)} prospective bases, {len(trials)} candidate cores", flush=True)
        tests = Counter()
        survivors = []
        candidates = sorted(trials)
        for c, status in zip(
            candidates, pool.imap(preliminary, candidates, chunksize=5), strict=True
        ):
            tests[status] += 1
            if status == "possible":
                survivors.append(c)
        print(f"{len(survivors)} candidates require full fan tests", flush=True)
        if replay:
            with gzip.open(certificate_file, "rt", encoding="ascii") as stream:
                recorded = [json.loads(line) for line in stream]
            if any(not isinstance(row, list) for row in recorded):
                raise ValueError("Expected a row for each candidate")
        else:
            recorded = [None] * len(survivors)
        cases = list(zip(survivors, recorded, strict=True))
        tasks = [(Path(binary).resolve(), cases[i : i + 64]) for i in range(0, len(cases), 64)]
        verdicts = (row for batch in pool.imap(_batch, tasks) for row in batch)
        parent, children, proofs = {}, {}, []
        for c, (proof, qs) in zip(survivors, verdicts, strict=True):
            proofs.append(proof)
            if qs is None:
                tests["fan excluded"] += 1
            elif not qs:
                tests["no compatible opening"] += 1
            else:
                assert children.keys().isdisjoint(qs)
                parent[c] = base(c)
                assert parent[c] == trials[c]
                children.update(dict.fromkeys(qs, c))
    bases = set(parent.values())
    bc = {b: i for i, b in enumerate(sorted(bases))}
    cc = {c: i for i, c in enumerate(sorted(parent))}
    counts = Counter()
    ancestry = io.StringIO()
    rows = csv.writer(ancestry, delimiter="\t", lineterminator="\n")
    rows.writerow(["type", "core", "base", "first_word"])
    for i, q in enumerate(sorted(children)):
        c = children[q]
        tag = classify(CoreTopology(q))
        counts[tag] += 1
        rows.writerow([i, cc[c], bc[parent[c]], tag])
    result = dict(
        candidates=len(inputs),
        tests=tests,
        unresolved=0,
        bases=len(bases),
        cores=len(parent),
        types=len(children),
        by_word_including_standards=counts,
    )
    maps = {
        "bases": bases,
        "cores": parent,
        "types": children,
        "unused": set(inputs) - bases,
        "undecided": [],
    }
    if replay:
        for name, items in maps.items():
            path = out / (name + ".json.gz")
            with gzip.open(path, "rt", encoding="ascii") as stream:
                stored = [tuple(map(tuple, item)) for item in json.load(stream)]
            if stored != sorted(items):
                raise ValueError("Replay mismatch for " + name)
        if ancestry.getvalue().encode("ascii") != (out / "ancestry.tsv").read_bytes():
            raise ValueError("Unexpected type, core or base ancestry")
        if result != json.loads((out / "development.json").read_text(encoding="ascii")):
            raise ValueError("Unexpected development counts")
    else:
        out.mkdir(exist_ok=True, parents=True)
        for name, items in maps.items():
            dump_maps(out / (name + ".json.gz"), items)
        with (
            certificate_file.open("wb") as file,
            gzip.GzipFile(filename="", mode="wb", fileobj=file, mtime=0) as stream,
        ):
            for row in proofs:
                stream.write(
                    (
                        json.dumps(row, sort_keys=True, allow_nan=False, separators=(",", ":"))
                        + "\n"
                    ).encode("ascii")
                )
        (out / "ancestry.tsv").write_bytes(ancestry.getvalue().encode("ascii"))
        summary(out / "development.json", result)
    return result


def develop(recognition_path, out, workers, binary):
    """Generate all contributing cores and their descendants from the prospective bases."""
    return _run(recognition_path, out, workers, binary, False)


def verify(recognition_path, out, workers, binary):
    """Rebuild the inverse images and check all recorded certificates and parent relations."""
    return _run(recognition_path, out, workers, binary, True)
