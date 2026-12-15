"""Largest remaining equiangular face. Plane sections and octagonal crowns."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
import numpy as np
from flint import ctx
from scipy.optimize import linprog
import b_caps as cap
import b_surface as surf
from b_surface import REAL, T, Z, B, ball, trig, fold_cosine
from reduction import CoreTopology, polygons_code
from maps import standard


@cache
def intrinsic_steps(word):
    """Use the independent planar basis 1,z, with z a primitive m-th root."""
    if len(set(word)) == 1 and len(word) == word[0]:
        m = word[0]
    elif set(word) == {3, 6}:
        m = 6
    else:
        raise ValueError("This face word needs a separate parquet dissection proof")
    if sum(Fraction(1, k) for k in word) != 1:
        raise ValueError("A face's exterior turns do not add to a full turn")
    twice_cos = -2 * trig(m, True)[0]
    u, v = REAL(1), REAL(0)
    steps = []
    for k in word[1:] + word[:1]:
        steps.append((u, v))
        for _ in range(m // k):
            # z^2 = 2 cos(2 pi/m) z - 1.
            u, v = -v, u + twice_cos * v
    return tuple(steps)


def echelon(rows):
    """Sparse exact row elimination over the algebraic numbers."""
    pivots = {}
    for source in rows:
        row = source.copy()
        while row:
            j = min(row)
            coeff = row.pop(j)
            if j not in pivots:
                pivots[j] = {k: v / coeff for k, v in row.items()}
                break
            for k, v in pivots[j].items():
                value = row.get(k, 0) - coeff * v
                if value == 0:
                    row.pop(k, None)
                else:
                    row[k] = value
    return pivots


def kernel_proposal(approx, pivots, denominator):
    values = [REAL(int(round(x * denominator))) / denominator for x in approx]
    for j, tail in sorted(pivots.items(), reverse=True):
        values[j] = -sum((v * values[k] for k, v in tail.items()), REAL(0))
    return values


class ImpossibleLengths(Exception):
    """The following multipliers prove that every metric on this map is impossible."""

    def __init__(self, multipliers, positive_edge):
        super().__init__("No positive lengths solve the intrinsic face closures")
        self.multipliers = multipliers
        self.positive_edge = positive_edge


def dual_obstruction(rows, matrix):
    """Seek y with A^T y >= 0 and at least one strict component (Gordan's alternative).

    A numerical dual only proposes zero coordinates. Enforce those coordinates
    exactly in the transpose, reconstruct y, and verify every sign before use.
    """
    m, n = matrix.shape
    dual = linprog(
        np.zeros(m),
        A_ub=-matrix.T,
        b_ub=np.zeros(n),
        A_eq=matrix.sum(axis=1)[None, :],
        b_eq=[1],
        bounds=(None, None),
        method="highs",
    )
    if not dual.success:
        return
    columns = [{} for _ in range(n)]
    for i, row in enumerate(rows):
        for j, value in row.items():
            columns[j][i] = value
    proposal = matrix.T @ dual.x
    for cutoff in (1e-9, 1e-12, 1e-6):
        pivots = echelon(col for col, z in zip(columns, proposal) if z <= cutoff)
        for denominator in (1, 4, 100, 10**6, 10**10, 10**14):
            y = kernel_proposal(dual.x, pivots, denominator)
            signs = [REAL.cmp(sum((c * y[i] for i, c in col.items()), REAL(0)), 0) for col in columns]
            if min(signs) >= 0 and max(signs) > 0:
                raise ImpossibleLengths(y, signs.index(1))


def positive_lengths(rows, n):
    matrix = np.zeros((len(rows), n))
    for i, row in enumerate(rows):
        for j, value in row.items():
            matrix[i, j] = float(ball(value))
    proposal = linprog(
        np.ones(n), A_eq=matrix, b_eq=np.zeros(len(rows)), bounds=(1, None), method="highs"
    )
    if not proposal.success:
        dual_obstruction(rows, matrix)
        raise ValueError("The numerical search did not propose positive shared lengths")
    pivots = echelon(rows)
    for denominator in (1, 4, 100, 10**6, 10**10, 10**14):
        lengths = kernel_proposal(proposal.x, pivots, denominator)
        if all(REAL.gt(x, 0) for x in lengths):
            if any(sum((v * lengths[k] for k, v in row.items()), REAL(0)) != 0 for row in rows):
                raise ArithmeticError("Exact kernel reconstruction failed")
            return lengths
    dual_obstruction(rows, matrix)
    raise ValueError("The reconstructed solution did not certify strict positivity")


def intrinsic_system(facets):
    edges, rows, uses = {}, [], defaultdict(int)
    for face in facets:
        if len(face.ring) != len(face.word) or len(face.ring) != len(set(face.ring)):
            raise ValueError("A labelled facet lacks a simple boundary cycle")
        closure = ({}, {})
        steps = intrinsic_steps(face.word)
        for (a, b), pair in zip(zip(face.ring, face.ring[1:] + face.ring[:1]), steps):
            j = edges.setdefault(tuple(sorted((a, b))), len(edges))
            uses[a, b] += 1
            for row, coeff in zip(closure, pair):
                if coeff != 0:
                    row[j] = coeff
        rows.extend(closure)
    if any(count != 1 or uses.get((b, a)) != 1 for (a, b), count in uses.items()):
        raise ValueError("The directed edges do not pair on a closed surface")
    return edges, rows


def witness(facets):
    edges, rows = intrinsic_system(facets)
    vals = positive_lengths(rows, len(edges))
    return cap.certify_realization(facets, {e: vals[i] for e, i in edges.items()})


def walk(root, n, stats, reverse=False):
    words = sorted(set(surf.menu(n)) - surf.rotations(B))
    stack = [root]
    while stack:
        fs = stack.pop()
        stats["nodes"] += 1
        try:
            skin = surf.IntervalSurface(fs)
        except surf.Invalid:
            continue
        if not skin.starts:
            assert len(skin.rays) - len(skin.halfedges) // 2 + len(fs) == 2
            yield fs
            continue
        move = surf.pivot(skin, reverse, words=words)
        if move is None:
            if n != 8 or fs != root:
                raise ArithmeticError("Unresolved boundary")
            marked = set(fs[0].ring)
            wall = tuple(tuple(k for k, v in zip(f.word, f.ring) if v in marked) for f in fs[1:])
            assert wall in (((4, 4), (6, 6)) * 4, ((6, 6), (4, 4)) * 4)
            assert all(f.word == cap.R or f.word in surf.rotations(Z) for f in fs[1:])
            stats["crown"] += 1
            continue
        edge, opts = move
        stack.extend(skin.advance(edge, x) for x in opts)


def series(n):
    return {
        standard(kind, n if kind in ("prism", "antiprism") else n // 2)
        for kind in ("prism", "antiprism", "end", "middle")
    }


def section_code(fs):
    # Preserve the temporary seam under canonicalization.
    return polygons_code([(fs[0].ring, (101,) * len(fs[0].ring)), *((f.ring, f.word) for f in fs[1:])])


def high(n):
    stats = Counter()
    found = set()
    with ctx.workprec(224):
        for k in (4, 5):
            threshold = fold_cosine(n, 6, 3)
            if any(not REAL.gt(fold_cosine(n // 2, a, b), threshold) for a, b in ((3, k), (k, 3))):
                continue
            for bracelet in cap.cap_bracelets(n // 4):
                initial = cap.start(k, bracelet)
                closures = {section_code(fs): fs for fs in walk(initial, n, stats)}
                assert set(closures) == {section_code(fs) for fs in walk(initial, n, Counter(), True)}
                stats["sections"] += 1
                stats["terminals"] += len(closures)
                for fs in closures.values():
                    try:
                        points = witness(fs)
                    except ImpossibleLengths:
                        stats["infeasible"] += 1
                        continue
                    rim = fs[0].ring
                    disk = [(f.ring, f.word) for f in fs[1:]]
                    full = cap.cut_antiprism(disk, rim)
                    cap.verify_geometry(points, disk, rim, full)
                    found.add(polygons_code(full))
    assert not found.intersection(series(n))
    return found | series(n), dict(stats)


def octagonal_layers():
    forbidden = surf.rotations(B)
    for i, r in enumerate(cap.rings(), 1):
        layers = cap.firstlayers((i, r))["layers"]
        sp = cap.layer_spokes(cap.SEED, r)
        test = cap.tests(tuple(ball(x) for pair in sp for x in pair))
        valid = [
            (e, b)
            for e, b in layers
            if not forbidden.intersection(e + b) and cap.rim_pass(cap.rim(e, b), test, True)
        ]
        yield r, cap.hinges(r), valid
    uniform = (T,) * 8
    yield uniform, (surf.fold_id(cap.symmetric_fold()),) * 8, [(uniform, uniform)]


def dimer(opened):
    # b_caps.upper() leaves two forced closed disks, distinguished by the top face.
    from b_caps import sub, add, dot, cross, pin

    x, y = pin()
    r = 1 / REAL(2).sqrt()
    h = REAL(1) / 2
    zero = REAL(0)
    q = y + h - r
    H = (h, q, (3 * h * h - q * q).sqrt())
    L = (r * y, r * y, (1 - y * y).sqrt())
    w = (zero, -y, L[2])
    u = sub(L, H)
    assert dot(H, L) == h and dot(w, u) == h
    W = add(H, w)
    lp = sub(W, L)
    assert dot(lp, (-r, r, zero)) == -h
    center = (h, h + r, zero)
    refl = lambda v: (-v[0], v[1], v[2])
    left = (zero, zero, zero)
    right = (2 * h, zero, zero)
    local = [left, right, L, add(right, refl(L)), H, H, W, W]
    points = []
    ids = []
    for i in range(4):
        row = []
        for j, v in enumerate(local):
            a, b, z = sub(v, center)
            if opened:
                # Minkowski addition of a horizontal square of unit side.
                a += h if j % 2 else -h
                b -= h
            for _ in range(i):
                a, b = -b, a
            point = (a, b, z)
            if point not in points:
                points.append(point)
            row.append(points.index(point))
        ids.append(row)
    faces = [(tuple(v for row in ids for v in row[:2]), cap.SEED)]
    for i, (a, b, l, m, hl, hr, wl, wr) in enumerate(ids):
        c, _, p, _, _, _, ww, _ = ids[(i + 1) % 4]
        for tri in [(a, l, hl), (b, m, hr), (hl, l, wl), (hr, m, wr)]:
            faces.append((tri, (3, 3, 3)))
        if opened:
            faces.append(((a, b, hr, hl), (3, 3, 6, 6)))
            faces.append(((hl, hr, wr, wl), (4,) * 4))
        else:
            faces.append(((a, b, hl), (3, 3, 3)))
        faces.append(((b, m, p, c), (4,) * 4))
        faces.append(((m, p, ww, wr), (6, 6, 3, 3)))
    top = tuple(dict.fromkeys(v for row in ids for v in row[-2:]))
    faces.append((top, (len(top),) * len(top)))

    for ring, word in faces:
        a, b, c = (points[v] for v in ring[:3])
        n = cross(sub(b, a), sub(c, a))
        signs = set()
        for i, w in enumerate(points):
            z = REAL.cmp(dot(n, sub(w, a)), 0)
            if i in ring:
                assert z == 0
            else:
                assert z != 0
                signs.add(z)
        assert len(signs) == 1
        for i, v in enumerate(ring):
            u = sub(points[ring[i - 1]], points[v])
            w = sub(points[ring[(i + 1) % len(ring)]], points[v])
            co, si = trig(word[i], True)
            factor = (dot(u, u) * dot(w, w)).sqrt()
            assert REAL.gt(factor, 0) and dot(u, w) == co * factor
            assert REAL.lt(dot(n, cross(u, w)), 0)
    return polygons_code(faces)


@cache
def phases(r):
    """Strict dihedral inequalities at the seam in the physical rim order."""
    walls = fold_cosine(8, 3, 4), fold_cosine(8, 4, 3)
    if r == (T,) * 8:
        lo, hi = cap.domain(T)
        assert lo == -hi and all(REAL.gt(lo + w, 0) for w in walls)
        return (0, 1)
    if all(len(f) == 3 for f in r):
        assert any(sum(Fraction(k - 2, k) for k in f) >= Fraction(7, 6) for f in r)
        return ()
    folds = cap.hinges(r)
    assert folds is not None
    return tuple(
        p
        for p in (0, 1)
        if all(REAL.gt(surf.decode_fold(x) + walls[(j - p) % 2], 0) for j, x in enumerate(folds))
    )


def crown(rim, p, fresh):
    roof = tuple(range(fresh, fresh + 8))
    yield roof, cap.SEED
    for i, v in enumerate(rim):
        j = (i + 1) % 8
        yield (v, rim[j], roof[j], roof[i]), (Z if i % 2 == p else cap.R)


def attach(parent):
    t = CoreTopology(parent)
    fs = [(tuple(t.vid[d] for d in f), tuple(t.label[d] for d in f)) for f in t.faces]
    for i, f in enumerate(t.faces):
        if len(f) != 8:
            continue
        r = []
        for d in f:
            v = d
            fan = []
            while True:
                v = t.twin[t.prev[v]]
                if v == d:
                    break
                fan.append(t.label[v])
            r.append(tuple(fan))
        for p in phases(tuple(r)):
            yield polygons_code([*fs[:i], *fs[i + 1 :], *crown(fs[i][0], p, len(parent))])


def eight():
    # The continuous-fold exclusions are shared with B (b_caps.check_all).
    stats = Counter()
    direct = {}
    with ctx.workprec(224):
        for ring, folds, layers in octagonal_layers():
            stats["rings"] += 1
            frames = cap._frames(ring, folds, cap.SEED)
            for e, b in layers:
                try:
                    root = cap.encode(
                        cap.first_disk(dict(edge_words=e, corner_words=b), frames, cap.SEED)
                    )
                except (cap.IncompatiblePanels, surf.Invalid):
                    continue
                for fs in walk(root, 8, stats):
                    direct.setdefault(polygons_code([(f.ring, f.word) for f in fs]), fs)
        stats["terminals"] = len(direct)
        parents = series(8) | {dimer(False), dimer(True)}
        for code, fs in direct.items():
            try:
                witness(fs)
            except ImpossibleLengths:
                stats["infeasible"] += 1
                continue
            parents.add(code)
        rim = tuple(range(8))
        children = {polygons_code([(rim, cap.SEED), *crown(rim, 0, 8)])}
        for code in parents:
            children.update(attach(code))
        stats["parents"] = len(parents)
        stats["children"] = len(children)
        return parents | children, dict(stats)
