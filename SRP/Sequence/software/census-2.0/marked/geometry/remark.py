"""Exclude a residual class by re-marking forced copies of the distinguished face."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from flint import arb
from collars import Fold
from caps import (
    add,
    mul,
    minus,
    neg,
    polygon,
    cap_possible,
    intersects,
    dot,
    cross,
    pi,
    cos,
    tips,
    allowed,
    raymatch,
    transfer,
    angle_bounds,
    cycle_closes,
)


def collar_faces(fold, states, turns):
    n = fold.n
    apothem = (1 + fold.C) / (2 * fold.S)
    base = [
        minus(mul(apothem, normal), mul(arb(1) / 2, t)) for t, normal in fold.frames
    ]
    faces = [base]
    for i, st in enumerate(states):
        j = (i + 1) % n
        faces.append(polygon(base[i], fold.frames[i][0], st[3], st[0]))
        faces.append(polygon(base[j], states[j][3], st[4], turns[i]))
    return faces, add(base[0], states[0][3])


def no_kernel(faces):
    # A positive linear dependence of four oriented normals gives a
    # necessary strict sign for the same combination of plane offsets.
    planes = []
    for f in faces:
        # Three different vertices of a regular polygon form a nonzero oriented normal.
        normal = cross(minus(f[1], f[0]), minus(f[-1], f[0]))
        planes.append((normal, dot(normal, f[0])))
    above = below = False
    for quad in combinations(planes, 4):
        (a, A), (b, B), (c, C), (d, D) = quad
        u, v, w, x = (
            dot(b, cross(c, d)),
            -dot(a, cross(c, d)),
            dot(a, cross(b, d)),
            -dot(a, cross(b, c)),
        )
        if all(y < 0 for y in (u, v, w, x)):
            u, v, w, x = -u, -v, -w, -x
        if not all(y > 0 for y in (u, v, w, x)):
            continue
        off = u * A + v * B + w * C + x * D
        if off > 0:
            above = True
        if off < 0:
            below = True
        if above and below:
            return True
    return False


def pivot_cap(edges, sectors):
    """For each possible meeting vertex propagate both ways between anchors."""
    n = len(sectors)
    edges = edges[:-1]
    opts = [
        allowed(s, dot(neg(edges[i]), edges[(i + 1) % n]))
        for i, s in enumerate(sectors)
    ]
    if not all(opts):
        return False
    anchors = []
    for i, words in enumerate(opts):
        if any(len(f) not in (1, 2) for f in words):
            continue
        l, r = neg(edges[i]), edges[(i + 1) % n]
        states = []
        for f in words:
            if len(f) == 1:
                states.append((f, r, l))
            else:
                vs = tips(l, r, cos[f[0]], cos[f[1]])
                if vs is None:
                    break
                states.extend((f, v, v) for v in vs)
        else:
            if not states:
                return False
            anchors.append((i, states))
    if not anchors:
        return True

    def ends(start, stop, dr, face, spoke):
        h = (start + dr) % n
        edge = edges[h] if dr == 1 else neg(edges[start])
        v = transfer(spoke, edge, face)
        if h == stop:
            return [(face, v)]
        l = neg(edges[h]) if dr == 1 else edges[(h + 1) % n]
        r = edges[(h + 1) % n] if dr == 1 else neg(edges[h])
        out = []
        for orig in opts[h]:
            f = orig if dr == 1 else orig[::-1]
            if not f:
                return None
            if f[0] != face:
                continue
            if len(f) == 1:
                if not raymatch(v, r):
                    continue
                rays = [l]
            elif len(f) == 2:
                if not dot(v, r).overlaps(cos[f[1]]):
                    continue
                rays = [v]
            elif len(f) == 3:
                rays = tips(v, r, cos[f[1]], cos[f[2]])
                if rays is None:
                    return None
            else:
                return None
            for ray in rays:
                further = ends(h, stop, dr, f[-1], ray)
                if further is None:
                    return None
                out.extend(further)
        return out

    def bridge(i, src, j, dst):
        if (i + 1) % n == j:
            return src[0][-1] == dst[0][0] and raymatch(
                transfer(src[2], edges[j], src[0][-1]), dst[1]
            )
        h = (i + 1) % n
        while h != j:
            left = ends(i, h, 1, src[0][-1], src[2])
            right = ends(j, h, -1, dst[0][0], dst[1])
            if left == [] or right == []:
                return False
            if left is not None and right is not None:

                def match(f):
                    if not f:
                        return True
                    for a, v in left:
                        for b, w in right:
                            if a != f[0] or b != f[-1]:
                                continue
                            if len(f) == 1:
                                if raymatch(v, edges[(h + 1) % n]) and raymatch(
                                    w, neg(edges[h])
                                ):
                                    return True
                            elif len(f) == 2:
                                if raymatch(v, w):
                                    return True
                            elif dot(v, w).overlaps(angle_bounds(f[1:-1])):
                                return True
                    return False

                if not any(match(f) for f in opts[h]):
                    return False
            h = (h + 1) % n
        return True

    graph = []
    for k, (i, ss) in enumerate(anchors):
        j, tt = anchors[(k + 1) % len(anchors)]
        layer = [
            {b for b, dst in enumerate(tt) if bridge(i, src, j, dst)} for src in ss
        ]
        if not any(layer):
            return False
        graph.append(layer)
    return cycle_closes(graph)


def make_strips(edges, sectors, origin):
    n = len(sectors)
    edges = edges[:-1]
    points = []
    for e in edges:
        origin = add(origin, e)
        points.append(origin)
    words = [
        allowed(s, dot(neg(edges[i]), edges[(i + 1) % n]))
        for i, s in enumerate(sectors)
    ]
    anchors = []
    for i, sec in enumerate(sectors):
        if len(sec) != 3:
            continue
        anchors.append((i, []))
        l, r = neg(edges[i]), edges[(i + 1) % n]
        for f in words[i]:
            if len(f) == 1:
                paths = [[l, r]]
            elif len(f) == 2:
                vs = tips(l, r, cos[f[0]], cos[f[1]])
                if vs is None:
                    raise ArithmeticError("uncertain anchor")
                paths = [[l, v, r] for v in vs]
            else:
                raise ArithmeticError("unrecognized anchor")
            anchors[-1][1].extend((f, path) for path in paths)

    def arms(start, stop, dr, f, path):
        h = (start + dr) % n
        edge = edges[h] if dr == 1 else neg(edges[start])
        v = transfer(path[-2], edge, f[-1])
        if h == stop:
            yield f[-1], v, {}
            return
        l = neg(edges[h]) if dr == 1 else edges[(h + 1) % n]
        r = edges[(h + 1) % n] if dr == 1 else neg(edges[h])
        for orig in words[h]:
            seq = orig if dr == 1 else orig[::-1]
            if not seq:
                raise ArithmeticError("empty sector")
            if seq[0] != f[-1]:
                continue
            if len(seq) == 1:
                paths = [[l, r]] if raymatch(v, r) else []
            elif len(seq) == 2:
                paths = [[l, v, r]] if dot(v, r).overlaps(cos[seq[1]]) else []
            elif len(seq) == 3:
                vs = tips(v, r, cos[seq[1]], cos[seq[2]])
                if vs is None:
                    raise ArithmeticError("singular middle fan")
                paths = [[l, v, t, r] for t in vs]
            else:
                raise ArithmeticError("continuous subarc")
            for path in paths:
                for end, sp, tail in arms(h, stop, dr, seq, path):
                    yield end, sp, tail | {h: (orig, path if dr == 1 else path[::-1])}

    tables = []
    for k, (i, opts) in enumerate(anchors):
        j, others = anchors[(k + 1) % len(anchors)]
        steps = (j - i) % n
        if steps != 4:  # Keep the short connector-only arcs unconstrained for now.
            tables.append(None)
            continue
        h = (i + 2) % n
        table = []
        for ai, (a, raw1) in enumerate(opts):
            left = list(arms(i, h, 1, a, raw1))
            for bi, (b, raw2) in enumerate(others):
                right = list(arms(j, h, -1, b[::-1], raw2[::-1]))
                for c, v, p1 in left:
                    for d, w, p2 in right:
                        for f in words[h]:
                            if not f:
                                raise ArithmeticError("pinched cap")
                            if (c, d) != (f[0], f[-1]):
                                continue
                            l, r = neg(edges[h]), edges[(h + 1) % n]
                            if len(f) == 1:
                                paths = (
                                    [[l, r]]
                                    if raymatch(v, r) and raymatch(w, l)
                                    else []
                                )
                            elif len(f) == 2:
                                paths = [[l, v, r]] if raymatch(v, w) else []
                            elif len(f) == 3:
                                paths = (
                                    [[l, v, w, r]]
                                    if dot(v, w).overlaps(cos[f[1]])
                                    else []
                                )
                            elif len(f) == 4:
                                vs = tips(v, w, cos[f[1]], cos[f[2]])
                                if vs is None:
                                    raise ArithmeticError("singular fan")
                                paths = [[l, v, t, w, r] for t in vs]
                            else:
                                raise ArithmeticError("unhandled degree")
                            for path in paths:
                                fans = (
                                    p1 | p2 | {h: (f, path), i: (a, raw1), j: (b, raw2)}
                                )
                                table.append((ai, bi, fans))
        tables.append(table)
    return anchors, tables


def partial_layers(fold, states, cs, edges, sectors):
    _, origin = collar_faces(fold, states, cs)
    anchors, tables = make_strips(edges, sectors, origin)

    def visit(k, assign, patch):
        if k == len(anchors):
            yield patch
            return
        j = (k + 1) % len(anchors)
        table = tables[k]
        if table is None:
            yield from visit(k + 1, assign, patch)
            return
        for a, b, fs in table:
            if assign.get(k, a) != a or assign.get(j, b) != b:
                continue
            yield from visit(k + 1, assign | {k: a, j: b}, patch | fs)

    yield from visit(0, {}, {})


def children(fold, polys, origin, edges, sectors):
    # In the remaining pattern the two triangles on either side of the
    # vertex-only pentagon have a single 7-gon completing their apex fan.
    p = origin
    out = []
    for i, s in enumerate(sectors):
        p = add(p, edges[i])
        if s in ((5, 3, 3), (3, 3, 5)):
            child = polygon(p, edges[i + 1], neg(edges[i]), 7)
            # Rim neighbours that must be matched by the child's collar.
            out.append((child, s))
    if len(out) != 2:
        raise ArithmeticError("unexpected child count")
    return out


def same(a, b):
    if len(a) != len(b):
        return False
    n = len(a)
    return any(
        all(raymatch(a[j], b[(k + j * step) % n]) for j in range(n))
        for k in range(n)
        for step in (-1, 1)
    )


def centre(face):
    return tuple(sum(v[j] for v in face) / len(face) for j in range(3))


def sep2(a, b):
    v = minus(a, b)
    return dot(v, v)


def matvec(M, v):
    return tuple(dot(row, v) for row in M)


def matmul(A, B):
    cols = list(zip(*B))
    return tuple(tuple(dot(row, col) for col in cols) for row in A)


def moves(fold, template):
    # Express every allowed child placement directly in the parent's local frame.
    # Direction 0 is chosen as the forward child; either traversal is allowed.
    child = template[15]
    centre0 = centre(child)
    m = (1 + fold.C) / (2 * fold.S)
    t0, n0 = fold.frames[0]
    for off, dr, sign in product(range(7), (-1, 1), (-1, 1)):
        # Child vertices 0 and 1 in the candidate parametrization.
        v0, v1 = child[off], child[(off + dr) % 7]
        t = minus(v1, v0)
        n = mul(1 / m, minus(mul(arb(1) / 2, add(v0, v1)), centre0))
        k = cross(n, t)
        M = tuple(
            tuple(
                n[i] * n0[j] + t[i] * t0[j] + (sign * k[i] if j == 2 else 0)
                for j in range(3)
            )
            for i in range(3)
        )
        mapped = [[add(centre0, matvec(M, v)) for v in f] for f in template]
        # Child zero is forced at old rim vertex 2, between Q0 and Q1.
        if any(
            not any(same(mapped[j], template[old]) for j in range(1, 15))
            for old in (2, 4)
        ):
            continue
        if intersects(template[:15] + mapped):
            continue
        # The NEXT forward child can be chosen to be more than unit distance
        # from the previous centre because the two candidates are >2 apart.
        if not sep2(centre(mapped[15]), (arb(0),) * 3) > 1:
            if sep2(centre(mapped[15]), (arb(0),) * 3) < 1:
                continue
        yield M, centre0


def force_chain(fold, template):
    if not sep2(centre(template[15]), centre(template[16])) > 4:
        raise ArithmeticError("insufficient child separation")
    step = list(moves(fold, template))
    if not step:
        return dict(moves=0, reason="incompatible neighbours")

    def hull(values):
        v = values[0]
        for w in values[1:]:
            v = v.union(w)
        return v

    T = tuple(
        tuple(hull([m[i][j] for m, c in step]) for j in range(3)) for i in range(3)
    )
    offset = tuple(hull([c[i] for m, c in step]) for i in range(3))
    frame = tuple(tuple(arb(int(i == j)) for j in range(3)) for i in range(3))
    pts = [(arb(0),) * 3]
    for _ in range(30):
        pts.append(add(pts[-1], matvec(frame, offset)))
        frame = matmul(frame, T)
    distances = [sep2(v, w) for i, v in enumerate(pts) for w in pts[:i]]
    if not all(x > arb(1) / 1000 for x in distances):
        raise ArithmeticError("chain centre separation unresolved")
    return dict(
        moves=len(step),
        centres=len(pts),
        pairs=len(distances),
        minimum_squared_separation=str(min(x.lower() for x in distances)),
    )


def certified_template(fold, states, cs, edges, sectors):
    """None means excluded, unsupported cases raise and remain open."""
    old, origin = collar_faces(fold, states, cs)
    if intersects(old) or no_kernel(old) or not pivot_cap(edges, sectors):
        return None
    if tuple(v[0] for v in states) != (3, 3, 5, 3, 5, 3, 5) or cs != [
        5,
        3,
        3,
        3,
        3,
        3,
        3,
    ]:
        raise ArithmeticError("unclassified collar pattern")
    anchors = [i for i, sec in enumerate(sectors) if sec in ((3, 3, 5), (5, 3, 3))]
    if anchors != [2, 14]:
        raise ArithmeticError("unexpected forced-face locations")
    count = 0
    for fans in partial_layers(fold, states, cs, edges, sectors):
        if any(i not in fans or fans[i][0] != (7,) for i in anchors):
            raise ArithmeticError("two child heptagons not forced")
        count += 1
    if count == 0:
        return None
    return (
        old + [poly for poly, _ in children(fold, old, origin, edges, sectors)],
        count,
    )


def finish(n, report):
    """Apply only after all complete family-producing subcases have been closed."""
    if n != 7 or report["finite"]["adjacent squares"].get("open"):
        return None
    if any(v["open"] for k, v in report["coverage"].items() if k.startswith("tri-")):
        return None
    fold = Fold(n)
    found = []
    totals = Counter()
    fans = 0
    for case, data in report["coverage"].items():
        for i, d in data["open"]:
            if d < 40:
                return None  # wait for sufficiently narrow input, never exclude at this cutoff
            totals["phase_boxes"] += 1
            for states, cs, e, s in fold.joined_rings(
                case, pi * arb(2 * i + 1, 1) / 2 ** (d + 1)
            ):
                if not cap_possible(e, s):
                    continue
                totals["local_candidates"] += 1
                result = certified_template(fold, states, cs, e, s)
                if result is None:
                    continue
                template, count = result
                found.append(template)
                fans += count
    if not found:
        return dict(remaining_templates=0, counts=dict(totals), open=[])
    # Union every possible template in the same indexing. No root is selected
    # numerically, and different heptagons need not realize the same fold.
    if any(list(map(len, t)) != list(map(len, found[0])) for t in found):
        raise ArithmeticError("template shape mismatch")

    def union(parts):
        lo = parts[0]
        for v in parts[1:]:
            lo = lo.union(v)
        return lo

    template = [
        [[union([t[i][j][k] for t in found]) for k in range(3)] for j in range(len(f))]
        for i, f in enumerate(found[0])
    ]
    # Each template corner has exactly one pentagon and two triangles beside
    # the marked heptagon. Positive defect is 24/7 degrees per corner.
    # The residual catalogue allows no vertex to see two different heptagons.
    return dict(
        remaining_templates=len(found),
        compatible_fan_paths=fans,
        counts=dict(totals),
        chain=force_chain(fold, template),
        open=[],
    )
