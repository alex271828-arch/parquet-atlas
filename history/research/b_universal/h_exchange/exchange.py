"""Diagnostic on the archived B/H bases left by direct P-preserving erasure.
Coordinates only suggest edits. Exact checks are equality of complete angle-labelled
target maps with pass-Z/boundary codes and recovery of the input from the edits.
Both spherical fans and their shared normals are verified over real algebraic
numbers. This experiment does not prove a universal reduction theorem.
"""

import argparse, gzip, json, sys
from fractions import Fraction
from collections import Counter, deque
from pathlib import Path
from itertools import combinations, product
from math import atan2, cos, sin, pi, acos, radians, degrees
import numpy as np
import z3 as z

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from census import CoreTopology, load_maps, OUT
from audit import positive, phase
from wheels import fingerprint
from parquet_sixty_q27_contract_maps import canonical
from parquet_pass_b_vertex_parents import clip
from h_coarse.erase import parent, supports, z_source, sig

DEST = OUT / "h-exchange"

from fold_test import c as C, tri, across, trig
from parquet_mixed_chains import REAL


def conv(x):
    return float(repr(x).split(" = ")[-1].split(" of ")[0].split("/")[0]) / (
        float(repr(x).split("/")[-1]) if "/" in repr(x) else 1
    )


def folds(t, require_square=(), exact=False):
    """Propagate scaled folds exactly. Only the geometric proposal uses floats."""
    key = lambda d: min(d, t.twin[d])
    todo = deque()
    quads = {}
    for s in t.stars:
        if len(s) == 3:
            for i, d in enumerate(s):
                todo.append(
                    (key(d), tri(t.label[d], t.label[s[(i + 1) % 3]], t.label[s[i - 1]]))
                )
        if len(s) == 4:
            for j, d in enumerate(s):
                quads.setdefault(key(d), []).append((s, j))
    known = {}
    used = set()
    while todo:
        i, val = todo.popleft()
        if i in known:
            assert known[i] == val
            continue
        known[i] = val
        for s, j in quads.get(i, ()):
            if s in used:
                continue
            used.add(s)
            f = s[j:] + s[:j]
            ans = across(*(C(t.label[d]) for d in f), val)
            assert ans is not None
            todo.extend((key(d), p) for d, p in zip(f[1:], ans[1:]))
    for d in require_square:
        assert (
            -3 * known[key(d)] == trig(t.label[d], True)[1] * trig(t.label[t.twin[d]], True)[1]
        )
    if exact:
        return [
            -known[key(d)] / trig(t.label[d], True)[1] / trig(t.label[t.twin[d]], True)[1]
            if key(d) in known
            else None
            for d in range(len(t.label))
        ]
    return [
        degrees(
            acos(
                conv(
                    -known[key(d)]
                    / trig(t.label[d], True)[1]
                    / trig(t.label[t.twin[d]], True)[1]
                )
            )
        )
        if key(d) in known
        else None
        for d in range(len(t.label))
    ]


def coordinates(t, orient=None):
    x = folds(t)
    pt = {}
    tang = {}
    d = orient if orient is not None else 0
    pt[t.fid[d]] = np.array([0.0, 0.0, 1.0])
    tang[d] = np.array([1.0, 0.0, 0.0])
    stack = [d]
    while stack:
        d = stack.pop()
        f = t.fid[d]
        n = pt[f]
        v = tang[d]
        u = t.follow[d]
        if u not in tang:
            a = 2 * pi / t.label[u]
            tang[u] = v * cos(a) + np.cross(n, v) * sin(a)
            stack.append(u)
        p = t.twin[d]
        if p not in tang and x[d] is not None:
            a = radians(x[d])
            j = t.fid[p]
            tang[p] = -v * cos(a) + n * sin(a)
            w = v * sin(a) + n * cos(a)
            if j in pt:
                assert np.linalg.norm(w - pt[j]) < 0.0005, (pt[j], w)
            pt[j] = w
            stack.append(p)
    assert len(tang) == len(t.twin)
    return np.array([pt[i] for i, f in enumerate(t.faces)]), np.array(
        [tang[d] for d in range(len(t.twin))]
    )


def desc(t, f):
    if len(f) == 3:
        return "T"
    if len(f) == 4:
        if t.label[f[0]] == 4:
            return "R"
        return "A" if t.label[f[0]] == t.label[f[2]] else "Z"
    if len(f) == 5:
        return "B" if t.label[f[0]] != 5 else "P"
    return "H"


def ico(h):
    """Dodecahedral vertices, edge midpoints and face centres on the unit sphere."""
    v = np.array([0.0, 0.0, 1.0])
    d = 2 / 3
    a = np.sqrt(5) / 3
    north = np.array(
        [[d * np.cos(t), d * np.sin(t), a] for t in np.arange(3) * 2 * np.pi / 3 + h]
    )
    near = np.array(
        [
            [2**1.5 / 3 * np.cos(h + t + s), 2**1.5 / 3 * np.sin(h + t + s), 1 / 3]
            for t in np.arange(3) * 2 * np.pi / 3
            for s in (-np.arccos(np.sqrt(5 / 8)), np.arccos(np.sqrt(5 / 8)))
        ]
    )
    W = np.vstack([v, north, near])
    V = np.vstack([W, -W])
    E = np.array(
        [
            (u + v) / np.linalg.norm(u + v)
            for u, v in combinations(V, 2)
            if abs(u @ v - a) < 1e-6
        ]
    )

    P = []
    for i, j, k in combinations(range(20), 3):
        n = np.cross(V[j] - V[i], V[k] - V[i])
        n /= np.linalg.norm(n)
        if n @ V[i] < 0:
            n = -n
        hits = np.flatnonzero(abs(V @ n - max(V @ n)) < 1e-6)
        if len(hits) == 5 and tuple(hits[:3]) == (i, j, k):
            P.append(n)
    assert len(V) == 20 and len(E) == 30 and len(P) == 12
    return V, E, np.array(P)


def adjacency(W):
    """The 15 mirror circles, split at intersections and cyclically ordered."""
    A = [[] for _ in W]
    planes = []
    for a, b in combinations(W[:20], 2):
        if abs(a @ b - np.sqrt(5) / 3) > 1e-5:
            continue
        u = np.cross(a, b)
        u /= np.linalg.norm(u)
        if any(abs(u @ v) > 1 - 1e-7 for v in planes):
            continue
        planes.append(u)
        h = np.cross(u, a)
        cycle = sorted(
            (np.arctan2(x @ h, x @ a), i) for i, x in enumerate(W) if abs(x @ u) < 1.0e-5
        )
        for (_, i), (_, j) in zip(cycle, cycle[1:] + cycle[:1]):
            A[i].append(j)
            A[j].append(i)
    for i, t in enumerate(A):
        a = W[i]
        b = W[t[0]]
        u = b - (a @ b) * a
        h = np.cross(a, u)
        t.sort(key=lambda j: np.arctan2(W[j] @ h, W[j] @ u))
    return A


W = np.vstack(ico(0))


def frames(t, p, v):
    """Try the two embeddings of a mirror diagram at each 3/6 normal."""
    fs = {}
    for j, f in enumerate(t.faces):
        if desc(t, f) not in "TBAZH":
            continue
        for k in [0, 1]:
            n = p[j]
            u = v[f[0]]
            u = cos(k * pi / 3) * u + sin(k * pi / 3) * np.cross(n, u)
            w = W @ np.array([u, np.cross(n, u), n])
            seq = tuple(i for i, d in enumerate(t.faces) if max(w @ p[i]) > 0.99999)
            if len(seq) >= 5:
                fs[seq] = w
    return fs


A = adjacency(W)


def pair(a, b):
    return tuple(sorted((a, b)))


def contains(a, b, p):
    return (
        abs(
            acos(np.clip(a @ p, -1, 1))
            + acos(np.clip(b @ p, -1, 1))
            - acos(np.clip(a @ b, -1, 1))
        )
        < 0.0002
    )


def path(W, i, pj, tol=0.0001):
    u = W[i]
    w = pj - u * (pj @ u)
    w /= np.linalg.norm(w)

    def direct(k):
        v = W[k]
        v = v - u * (v @ u)
        return w @ v / np.linalg.norm(v)

    k = max(A[i], key=direct)
    assert direct(k) > 1 - tol, (i, k, direct(k))
    r = [(i, k)]
    while contains(u, pj, W[k]) and pj @ W[k] < 1 - tol:
        i, k = k, A[k][(A[k].index(i) + len(A[k]) // 2) % len(A[k])]
        r.append((i, k))
    return r


def tiling(t, p, F, W):
    """Allow edits inside cells lying wholly on this diagram. Freeze the rim."""
    F = set(F)
    old = {i: int(np.argmax(W @ p[i])) for i in F}
    E = {pair(t.fid[d], t.fid[f]) for d, f in enumerate(t.twin)}
    arcs = set()
    for i, j in E:
        if i in F and j in F:
            arcs.update(pair(*e) for e in path(W, old[i], p[j]))
        elif i in F:
            arcs.add(pair(*path(W, old[i], p[j])[0]))
        elif j in F:
            arcs.add(pair(*path(W, old[j], p[i])[0]))
    valid = []
    for s in t.stars:
        if all(t.fid[d] in F for d in s):
            q = p[[t.fid[d] for d in s]]
            z0 = np.cross(q, np.roll(q, -1, axis=0))
            z0 *= np.sign(z0 @ q.mean(0))[:, None]
            valid.append(z0)

    def inside(u):
        return any(min(z0 @ u) > -0.0002 for z0 in valid)

    chosen = set()
    for i, N in enumerate(A):
        for j in N:
            if i > j:
                continue
            a = W[i] + W[j]
            b = np.cross(W[i], W[j])
            if inside(a + 0.01 * b) and inside(a - 0.01 * b):
                chosen.add((i, j))
    return arcs, chosen, old


def bitseq(n):
    """No ray, a straight pair, or legal sectors on the five-word alphabet."""
    for h in product([False, True], repeat=n):
        a = [i for i, b in enumerate(h) if b]
        if not a:
            yield h
            continue
        gaps = [(x - y) % n for x, y in zip(a, a[-1:] + a)]
        if (
            len(a) == 2
            and min(gaps) == n // 2
            or (
                len(a) >= 3
                and all(g in {1, 2} for g in gaps)
                and (
                    n == 4 and len(a) == 4 or n == 6 and len(a) <= 4 or n == 10 and len(a) == 5
                )
            )
        ):
            yield h


def changes(t, p, F, W):
    """Keep, erase or insert subarcs, charging one per change."""
    arcs, chosen, old = tiling(t, p, F, W)
    active = set(x for i, j in chosen for x in (i, j)) | set(old.values())
    s = z.Optimize()
    e = {ij: z.Bool("e%d_%d" % ij) for ij in chosen}
    for i in active:
        h = [e.get(pair(i, j), pair(i, j) in arcs) for j in A[i]]
        s.add(z.Or(*(z.And(*(x == y for x, y in zip(h, mask))) for mask in bitseq(len(h)))))
    s.minimize(z.Sum([z.If(e[k] == bool(k in arcs), 0, 1) for k in chosen]))
    while s.check() == z.sat:
        m = s.model()
        new = (arcs - chosen) | {k for k in chosen if m.eval(e[k])}
        yield arcs - new, new - arcs, old
        s.add(z.Or(*(e[k] != bool(k in new) for k in chosen)))


def op(t, p, fs, table):
    """Apply proposed changes to the spherical graph and suppress straight pairs."""
    edges = {pair(t.fid[d], t.fid[u]) for d, u in enumerate(t.twin)}
    pts = list(p)
    for F, W in fs.items():
        r = table[F]
        assert r is not None
        rem, add, old = r
        ix = {v: k for k, v in old.items()}
        for e in rem | add:
            for i in e:
                if i not in ix:
                    ix[i] = len(pts)
                    pts.append(W[i])
        for i, j in list(edges):
            if i not in F or j not in F:
                continue
            q = path(W, old[i], p[j])
            if all(pair(a, b) not in rem for a, b in q) and all(b not in ix for a, b in q[:-1]):
                continue
            edges.remove((i, j))
            for a, b in q:
                if pair(a, b) in rem:
                    continue
                for k in (a, b):
                    if k not in ix:
                        ix[k] = len(pts)
                        pts.append(W[k])
                edges.add(pair(ix[a], ix[b]))
        for a, b in add:
            edges.add(pair(ix[a], ix[b]))
    assert all(i != j for i, j in edges)
    while True:
        hv = Counter(x for e in edges for x in e)
        q = next((j for j in hv if hv[j] == 2), None)
        if q is None:
            break
        i, j = [x for e in edges if q in e for x in e if x != q]
        assert contains(pts[i], pts[j], pts[q]), (i, j, q)
        edges.remove(pair(i, q))
        edges.remove(pair(j, q))
        edges.add(pair(i, j))
    return rebuild(pts, edges)


def rebuild(p, edges):
    """Infer cyclic order and integer sectors for a candidate, then check its map separately."""
    tangent = {}
    for i, j in edges:
        for a, b in ((i, j), (j, i)):
            u = p[b] - (p[a] @ p[b]) * p[a]
            u /= np.linalg.norm(u)
            tangent[a, b] = u
    labels = {}
    follow = {}
    for i in {k for e in edges for k in e}:
        nb = [d for d in tangent if d[0] == i]
        u = tangent[nb[0]]
        v = np.cross(p[i], u)
        a = sorted((atan2(v @ tangent[d], u @ tangent[d]), d) for d in nb)
        for h, (q, d) in enumerate(a):
            l = (q - a[h - 1][0]) % (2 * pi)
            k = 2 * pi / l
            assert abs(round(k) - k) < 0.001 and round(k) >= 3, (k, i, d)
            labels[d] = int(round(k))
            follow[d] = a[(h + 1) % len(a)][1]
    return {(i, j): (k, follow[i, j][1]) for (i, j), k in labels.items()}


def code(arcs):
    # Each dart (i,j) is an edge pointing out of the normal i to j.
    # Its record (k,h) gives the preceding sector and the next neighbour.
    ix = {d: j for j, d in enumerate(sorted(arcs))}
    c = canonical(
        [arcs[d][0] for d in ix],
        [ix[i, arcs[i, j][1]] for i, j in ix],
        [ix[j, i] for i, j in ix],
    )
    CoreTopology(c)
    return c


def rotation(t):
    return {
        (t.fid[d], t.fid[o]): (t.label[d], t.fid[t.twin[t.follow[d]]])
        for d, o in enumerate(t.twin)
    }


def clipped(t, tip):
    """Keep the old normal indices and append one new square centre."""
    from parquet_pass_b_vertex_parents import clipped_faces
    from parquet_rim10_search_topology import oriented_faces

    b = tuple(zip(t.label, t.follow, t.twin))
    recipe = dict(tips=[tip], contacts=[])
    choices = oriented_faces([(tuple(u), tuple(w)) for u, w in clipped_faces(b, recipe)])
    darts = {}
    labels, following = [], []
    for ring, w in choices:
        start = len(labels)
        for j, (a, b0) in enumerate(zip(ring, ring[1:] + ring[:1])):
            darts[a, b0] = len(labels)
            following.append(start + (j + 1) % len(w))
            labels.append(w[j])
    u = CoreTopology(tuple(zip(labels, following, [darts[b0, a] for a, b0 in darts])))
    assert code(rotation(u)) == clip(b, recipe)
    return u


def erase_square(t, s):
    u = clipped(t, s[0])
    for dead, words in supports(u):
        order, labels, following = {}, {}, {}
        for i, (f, w) in enumerate(zip(u.faces, words)):
            kept = [d for d in f if not dead >> min(d, u.twin[d]) & 1]
            following.update(zip(kept, kept[1:] + kept[:1]))
            labels.update(zip(kept, w))
        for d, k in labels.items():
            j = u.twin[d]
            while j not in labels:
                j = u.twin[following[j]]
            order[d] = u.fid[j]
        target = {(u.fid[d], order[d]): (k, order[following[d]]) for d, k in labels.items()}
        assert code(target) == parent(u, dead, words)
        yield (
            target,
            dict(
                method="square",
                tip=s[0],
                clip_arcs=rows(rotation(u)),
                erase=[i for i in range(len(u.twin)) if dead >> i & 1],
            ),
        )


def proposals(t):
    for s in t.stars:
        if len(s) == 4 and all(t.label[d] == 3 for d in s):
            folds(t, require_square=s)
            yield from erase_square(t, s)
    p, v = coordinates(t)
    fs = frames(t, p, v)
    assert sum(len(q) for q in fs) == len(set().union(*fs))
    # All observed two-domain cases need only the nearest pair. On a
    # single diagram continue past a nonpositive proposal until success.
    assert 1 <= len(fs) <= 2
    domains = [changes(t, p, F, w) for F, w in fs.items()]
    combinations = (
        ((x,) for x in domains[0]) if len(fs) == 1 else [tuple(next(d) for d in domains)]
    )
    for updates in combinations:
        arcs = op(t, p, fs, dict(zip(fs, updates)))
        witness = [
            dict(normal_index=sorted(old.items()), remove=sorted(r), add=sorted(a))
            for r, a, old in updates
        ]
        yield arcs, dict(method="net", domains=witness)


def rows(a):
    return sorted([i, j, k, h] for (i, j), (k, h) in a.items())


def read_rows(r):
    return {(i, j): (k, h) for i, j, k, h in r}


def apply(a, remove, add):
    copy = a.copy()
    for d, v in read_rows(remove).items():
        assert copy[d] == v
        del copy[d]
    for d, v in read_rows(add).items():
        assert d not in copy
        copy[d] = v
    return copy


def witness(b, known):
    t = CoreTopology(b)
    original = rotation(t)
    assert code(original) == b
    for target, how in proposals(t):
        m = code(target)
        if not positive(m):
            continue
        assert m in known
        gone = rows({d: v for d, v in original.items() if target.get(d) != v})
        new = rows({d: v for d, v in target.items() if original.get(d) != v})
        assert code(apply(original, gone, new)) == m
        assert code(apply(target, new, gone)) == b
        return dict(
            base=fingerprint(b),
            source=b,
            source_signature=sig(b),
            parent=fingerprint(m),
            target=m,
            target_signature=sig(m),
            target_rows=rows(target),
            removed_arcs=sorted((i, j) for i, j in original.keys() - target.keys() if i < j),
            added_arcs=sorted((i, j) for i, j in target.keys() - original.keys() if i < j),
            old_rows=gone,
            new_rows=new,
            proposal=how,
        )
    raise ValueError(fingerprint(b))


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def lin(x, a, y, b):
    return tuple(x * u + y * v for u, v in zip(a, b))


def unit(x):
    d = dot(x, x).sqrt()
    assert d != 0
    return tuple(t / d for t in x)


def at(n, r):
    return unit(lin(1, r, -dot(n, r), n))


def turn(n, v, k):
    return lin(-C(k), v, trig(k, True)[1], cross(n, v))


def exact_normals(t):
    """Develop along the spanning set of exactly determined folds."""
    cc = folds(t, exact=True)
    normals = {t.fid[0]: tuple(map(REAL, (0, 0, 1)))}
    ray = {0: tuple(map(REAL, (1, 0, 0)))}
    stack = [0]
    while stack:
        d = stack.pop()
        n, v = normals[t.fid[d]], ray[d]
        nxt = t.follow[d]
        if nxt not in ray:
            ray[nxt] = turn(n, v, t.label[nxt])
            stack.append(nxt)
        a = cc[d]
        o = t.twin[d]
        if a is None or o in ray:
            continue
        s = (1 - a * a).sqrt()
        q = lin(a, n, s, v)
        ray[o] = lin(-a, v, s, n)
        assert normals.setdefault(t.fid[o], q) == q
        stack.append(o)
    assert len(normals) == len(t.faces)
    return normals


def complete(a, normals):
    # At an old normal with one known neighbour, the prescribed sectors fix
    # every tangent. Two independent tangents at old normals determine a new
    # normal as the intersection of two great circles, with sign fixed by a ray.
    normals = normals.copy()
    missing = {i for i, j in a} - normals.keys()
    while missing:
        before = len(missing)
        rays = {}
        for i, j in a:
            if i not in normals or j not in normals or (i, j) in rays:
                continue
            n = normals[i]
            v = at(n, normals[j])
            while (i, j) not in rays:
                rays[i, j] = v
                j = a[i, j][1]
                v = turn(n, v, a[i, j][0])
        for j in list(missing):
            info = [(cross(normals[i], v), v) for (i, k), v in rays.items() if k == j]
            for (x, v), (y, w) in combinations(info, 2):
                d = cross(x, y)
                if dot(d, d) == 0:
                    continue
                if REAL.lt(dot(d, v), 0):
                    d = tuple(-r for r in d)
                normals[j] = unit(d)
                missing.remove(j)
                break
        assert len(missing) < before, missing
    return normals


def strict_sphere(a, normals):
    """Check the entire oriented fan using exact algebraic arithmetic."""
    for i in {i for i, j in a}:
        assert dot(normals[i], normals[i]) == 1
        assert sum(Fraction(1, k) for (h, j), (k, u) in a.items() if h == i) == 1
    rays = {(i, j): at(normals[i], normals[j]) for i, j in a}
    for i, j in a:
        h = a[i, j][1]
        assert rays[i, h] == turn(normals[i], rays[i, j], a[i, h][0])
    # Every cell is a strictly convex spherical polygon. Every side has
    # every remaining vertex strictly on its right in this orientation.
    unseen = set(a)
    while unseen:
        i, j = start = min(unseen)
        cycle = []
        while True:
            unseen.remove((i, j))
            cycle.append(i)
            i, j = j, a[j, i][1]
            if (i, j) == start:
                break
        assert len(set(cycle)) == len(cycle)
        for i, j in zip(cycle, cycle[1:] + cycle[:1]):
            z0 = cross(normals[i], normals[j])
            for h in cycle:
                if h not in (i, j):
                    assert REAL.lt(dot(z0, normals[h]), 0)


def verify_shared_normals(t, a):
    n = exact_normals(t)
    strict_sphere(rotation(t), n)
    m = complete(a, n)
    strict_sphere(a, m)


def run(verify_only):
    phase.install()
    controls = json.loads(gzip.decompress((OUT / "h-coarse/witnesses.json.gz").read_bytes()))
    selected = {
        r["base"]
        for r in controls
        if not any(p["in_Z"] and p["keep_P"] for p in r["direct"]["parents"])
    }
    known = z_source()
    originals = load_maps(OUT / "bases.json.gz")
    path = DEST / "witnesses.json.gz"
    if verify_only:
        return check(path, originals, selected, known, controls)
    results = []
    for b in sorted(originals):
        if fingerprint(b) not in selected:
            continue
        r = witness(b, known)
        print(
            r["base"][:12],
            r["proposal"]["method"],
            r["parent"][:12],
            r["target_signature"],
            flush=True,
        )
        results.append(r)
    assert selected == {r["base"] for r in results}
    DEST.mkdir(exist_ok=True)
    path = DEST / "witnesses.json.gz"
    path.write_bytes(
        gzip.compress(json.dumps(results, separators=(",", ":")).encode(), mtime=0)
    )

    check(path, originals, selected, known, controls)


def check(path, originals, selected, known, controls):
    records = json.loads(gzip.decompress(path.read_bytes()))
    assert len(records) == len(selected)
    assert {r["base"] for r in records} == selected
    for r in records:
        target = read_rows(r["target_rows"])
        m = tuple(map(tuple, r["target"]))
        assert code(target) == m and m in known and positive(m)
        b = tuple(map(tuple, r["source"]))
        assert b in originals and fingerprint(b) == r["base"] and fingerprint(m) == r["parent"]
        t = CoreTopology(b)
        original = rotation(t)
        assert apply(target, r["new_rows"], r["old_rows"]) == original
        assert apply(original, r["old_rows"], r["new_rows"]) == target
        assert [list(e) for e in sorted(original.keys() - target.keys()) if e[0] < e[1]] == r[
            "removed_arcs"
        ]
        assert [list(e) for e in sorted(target.keys() - original.keys()) if e[0] < e[1]] == r[
            "added_arcs"
        ]
        verify_shared_normals(t, target)
    direct = {
        p["code"]
        for row in controls
        for p in row["direct"]["parents"]
        if p["in_Z"] and p["keep_P"]
    }
    bases = {r["parent"] for r in records}
    print(
        "Exact common-normal witnesses",
        len(records),
        "parents",
        len(bases),
        "already direct",
        len(bases & direct),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Replay the integral edits and exact common normals only.",
    )
    run(parser.parse_args().verify)
