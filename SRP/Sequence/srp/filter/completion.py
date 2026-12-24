"""Complete squared distances and test both closed charts of each selected hinge.

Three distances to corners of a regular face determine all the others.
Bounds in units of 2^-60 give necessary checks at each new vertex.
The certificate binds the whole input map, including the faces used in
completion. Its direct_plan_faces field identifies the original panels.

Rooting each hinge at both ends and on both sides for ties gives a code
up to map automorphisms. Try representatives across incident face sizes.
Every unexplored branch keeps its candidate.
"""

import sys
from collections import defaultdict
from functools import lru_cache
from itertools import islice
from math import inf, isqrt, nextafter

from flint import ctx

from .certificates import fingerprint
from .folds import side
from .panels import FacePatch, chord_table, cover, rooted_faces

FORMAT = "refined-hinge-charts-v1"
PANEL_LIMIT = 6
BUDGET = dict(depth_limit=25, cell_limit=32768, visit_limit=800)
S = 1 << 60
ZERO, ONE = (0, 0), (S, S)


class Empty(Exception):
    """A necessary interval was proved empty."""


def evaluate(faces):
    """Require consistent metric completion and test both charts on each rooted panel."""
    with ctx.workprec(120):
        return _evaluate(tuple(tuple(face) for face in faces))


def _evaluate(faces):
    if not faces or any(not 3 <= len(f) <= 11 or len(set(f)) != len(f) for f in faces):
        raise ValueError("expected polygon faces of sizes 3–11")
    if sys.float_info.radix != 2 or sys.float_info.mant_dig != 53:
        return dict(excluded=False, reason="unsupported_float_format", certificate=None)
    base = dict(format=FORMAT, faces_sha256=fingerprint(faces))
    try:
        ds = metric(faces)
        original = {v: set(row) for v, row in ds.items()}
        completion = augment(faces, ds)
    except Empty as exc:
        return dict(
            excluded=True,
            reason=str(exc),
            certificate=dict(base, test="completed_metric", contradiction=str(exc)),
        )

    extra = {v: {w: b for w, b in row.items() if w not in original[v]} for v, row in ds.items()}
    patch = FacePatch(faces, list(range(len(faces))))
    count = 0
    for seeds, steps, labels, supply in islice(rooted_hinges(patch), PANEL_LIMIT):
        count += 1
        checked, table, total = distance_checks(steps, labels, extra)
        result = cover("panel", checked, distance_table=table, **BUDGET)
        if result is not None:
            proof = dict(
                base,
                test="panel",
                seed_faces=list(seeds),
                direct_plan_faces=sorted(supply),
                completed_distance_checks=total,
                **result,
            )
            return dict(
                excluded=True,
                reason="refined_panel_cover_exhausted",
                certificate=proof,
                charts=dict(panel=count),
                metric_completion=completion,
            )
    return dict(
        excluded=False,
        reason="refined_charts_undecided",
        certificate=None,
        charts=dict(panel=count),
        metric_completion=completion,
    )


def replay(faces, proof):
    """Reconstruct the winning programs and partitions from the face cycles."""
    if not isinstance(proof, dict) or proof.get("format") != FORMAT:
        return False
    if proof.get("faces_sha256") != fingerprint(faces):
        return False
    result = evaluate(faces)
    return result["excluded"] and result["certificate"] == proof


def rooted_hinges(patch):
    """One representative per rooted two-face chart up to map automorphisms."""
    views = {}
    for edge, adjacent in patch.edges.items():
        if len(adjacent) != 2:
            continue
        a, b = adjacent
        if patch.face_sets[a] & patch.face_sets[b] != set(edge):
            continue
        # Mark the larger polygon first. Include both orientations of the hinge,
        # and both choices of fixed face if they have the same size.
        length = max(len(patch.faces[a]), len(patch.faces[b]))
        choices = []
        for fixed in adjacent:
            if len(patch.faces[fixed]) != length:
                continue
            for u, v in (edge, edge[::-1]):
                cycles, labels, face_ids = rooted_faces(patch, fixed, u, v)
                other = next(fi for fi in adjacent if fi != fixed)
                bindex = face_ids.index(other)
                choices.append(((cycles, bindex), labels, face_ids))
        key, labels, face_ids = min(choices, key=lambda row: row[0])
        if key not in views:
            fixed, hinged = face_ids[0], face_ids[key[1]]
            views[key] = (patch.score_seed(fixed, hinged), labels, face_ids)
    # Select across different incident polygon pairs before taking lower-ranked
    # hinges within a pair. A seed score estimates how many constraints it exposes.
    groups = {}
    for key, (score, labels, face_ids) in views.items():
        cycles, other = key
        pair = len(cycles[0]), len(cycles[other])
        groups.setdefault(pair, []).append((score, key, labels, face_ids))
    ranked = []
    for rows in groups.values():
        rows.sort(key=lambda row: (row[0], row[1]), reverse=True)
        ranked.extend((rank, *row) for rank, row in enumerate(rows))
    ranked.sort(key=lambda row: (row[0], tuple(-v for v in row[1]), row[2]))
    for _, _, (cycles, other), labels, face_ids in ranked:
        working = FacePatch(cycles, list(range(len(cycles))))
        _, steps, supply = working.build(0, other)
        yield (face_ids[0], face_ids[other]), steps, labels, [face_ids[i] for i in supply]


def distance_checks(steps, labels, extra):
    """Use derived interval distances as checks only. Equality rules keep exact chord codes."""
    base = chord_table().splitlines()
    initial_count = int(base[0])
    intervals = {}
    known = {}
    checked = 0
    result = []
    for op, checks in steps:
        vertex = labels[op[1]]
        attached = list(checks)
        for other, bound in extra.get(vertex, {}).items():
            if other not in known:
                continue
            if bound not in intervals and initial_count + len(intervals) >= 127:
                continue
            code = intervals.setdefault(bound, initial_count + 1 + len(intervals))
            attached.append((known[other], code))
            checked += 1
        result.append((op, attached))
        known[vertex] = op[1]
    rows = list(base[1:])
    for low, high in intervals:
        # A zero dyadic endpoint converts exactly. Avoid subnormal text that
        # some standard C++ streams reject on macOS.
        left = 0.0 if low == 0 else nextafter(low / S, -inf)
        right = 0.0 if high == 0 else nextafter(high / S, inf)
        rows.append(f"{left} {right}")
    return result, str(len(rows)) + "\n" + "\n".join(rows) + "\n", checked


# Squared distances on regular faces.


@lru_cache(maxsize=9)
def _chords(n):
    return tuple(add(sq(x), sq(y)) for x, y in polygon(n)[: n // 2 + 1])


def metric(faces):
    """Every pair of vertices of a regular face has a prescribed squared distance."""
    distances = defaultdict(dict)
    for face in faces:
        chords = _chords(len(face))
        for i, u in enumerate(face):
            for j in range(i + 1, len(face)):
                v = face[j]
                expected = chords[min(j - i, len(face) - (j - i))]
                if v in distances[u]:
                    try:
                        expected = meet(expected, distances[u][v])
                    except Empty:
                        raise Empty("inconsistent_face_chords") from None
                distances[u][v] = distances[v][u] = expected
    return distances


def cross2(u, v):
    return sub(mul(u[0], v[1]), mul(u[1], v[0]))


def diff2(u, v):
    return sub(u[0], v[0]), sub(u[1], v[1])


@lru_cache(maxsize=16384)
def weights(n, a, b, c, j):
    """Barycentric weights of corner j for three distinct CCW corners a,b,c."""
    poly = polygon(n)
    u, v, w = (diff2(poly[k], poly[a]) for k in (b, c, j))
    area = cross2(u, v)
    if area[0] <= 0:
        return None
    return div(cross2(w, v), area), div(cross2(u, w), area)


def augment(faces, distances):
    """Tighten existing symmetric squared-distance bounds in place.

    On a circle, the squared distance to an arbitrary X is an affine function
    of the point on the circle, because its squared norm about the center is
    constant. Three regular face vertices therefore bound distances to all
    others. Zero distance between different labels violates proper embedding.
    """
    derived = 0
    vertices = tuple(sorted(distances))
    for sweep in range(3):
        changed = False
        for f in faces:
            if len(f) < 4:
                continue
            corners = set(f)
            for x in vertices:
                if x in corners:
                    continue
                ds = distances[x]
                given = [i for i, v in enumerate(f) if v in ds]
                if len(given) < 3:
                    continue
                a, b, c = given[:3]
                da = ds[f[a]]
                db, dc = sub(ds[f[b]], da), sub(ds[f[c]], da)
                for j, v in enumerate(f):
                    if j in (a, b, c):
                        continue
                    coeff = weights(len(f), a, b, c, j)
                    if coeff is None:
                        continue
                    bound = add(da, add(mul(coeff[0], db), mul(coeff[1], dc)))
                    prior = ds.get(v)
                    if prior is not None:
                        bound = max(prior[0], bound[0]), min(prior[1], bound[1])
                    if bound[1] <= 0 or bound[1] < bound[0]:
                        raise Empty(f"inconsistent_completed_distance_{x}_{v}")
                    bound = max(0, bound[0]), bound[1]
                    if bound != prior:
                        changed = True
                        derived += int(prior is None)
                        ds[v] = distances[v][x] = bound
        if not changed:
            break
    return dict(new_distances=derived, completion_sweeps=sweep + 1)


# Outward-rounded dyadic intervals and unit polygons.


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def neg(a):
    return -a[1], -a[0]


def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return min(p) // S, -(-max(p) // S)


def sq(a):
    lo = 0 if a[0] <= 0 <= a[1] else min(a[0] ** 2, a[1] ** 2)
    return lo // S, -(-max(a[0] ** 2, a[1] ** 2) // S)


def sqrt(a):
    if a[1] < 0:
        raise Empty("negative_radicand")
    hi = isqrt(a[1] * S)
    return isqrt(max(a[0], 0) * S), hi + (hi * hi != a[1] * S)


def div(a, b):
    # All denominators come with a positive lower bound.
    if b[0] <= 0:
        raise ArithmeticError("uncertain interval denominator")
    return mul(a, (S * S // b[1], -(-(S * S) // b[0])))


def meet(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    if lo > hi:
        raise Empty("disjoint_intervals")
    return lo, hi


@lru_cache(maxsize=9)
def turn(n):
    if n in (3, 4, 6):
        c = {3: (-S // 2, -S // 2), 4: ZERO, 6: (S // 2, S // 2)}[n]
    else:
        c = neg(side(n, S))
    return c, sqrt(sub(ONE, sq(c)))


@lru_cache(maxsize=9)
def polygon(n):
    """Unit polygon with first edge from (0,0) to (1,0) and positive second coordinate."""
    c, s = turn(n)
    x, y, dx, dy = ZERO, ZERO, ONE, ZERO
    result = []
    for _ in range(n):
        result.append((x, y))
        x, y = add(x, dx), add(y, dy)
        dx, dy = sub(mul(c, dx), mul(s, dy)), add(mul(s, dx), mul(c, dy))
    return tuple(result)
