"""Hinged panels, reflected caps and the two closed hinge charts.

Each plan starts with adjacent faces, then places additional vertices
by affine completion or intersection of three spheres. Only a complete
partition of both charts proves emptiness. The remaining hinge bins
constrain the shared-star network.
"""

import ctypes
import hashlib
import math
import struct
import sys
from collections import defaultdict, deque
from functools import lru_cache
from itertools import combinations, islice
from pathlib import Path
from threading import Lock

from flint import arb, ctx

from srp.native import library

from . import folds as iv

DEPTH = 25
CELL_LIMIT = 65536
VISIT_LIMIT = 800
PANEL_PLANS = 6
MIRROR_PLANS = 16
MIRROR_BUDGET = dict(depth_limit=28, cell_limit=800000, visit_limit=5000)
PIN_BINS = 128
PIN_DEPTH = 1
FULL_MASK = (1 << PIN_BINS) - 1


def check(faces):
    """Test panel and mirror plans and intersect the pins on each common edge."""
    if sys.float_info.radix != 2 or sys.float_info.mant_dig != 53:
        return dict(excluded=False, reason="unsupported_float_format")
    # Native point storage is indexed by label. Preserve the caller's edge
    # labels in every returned pin while building plans on compact integers.
    input_vertices = sorted({v for face in faces for v in face})
    dense = {v: i for i, v in enumerate(input_vertices)}
    faces = [[dense[v] for v in face] for face in faces]
    charts = {"panel": 0, "mirror": 0}
    masks = {}
    pin_sources = []
    root_patch = None
    for mode, indices in panel_sets(faces):
        patch = FacePatch(faces, indices)
        if mode == "full":
            root_patch = patch
        for _, steps, a, b, support in patch.plans(PANEL_PLANS):
            charts["panel"] += 1
            evidence = cover("panel", steps)
            if evidence:
                return dict(
                    excluded=True,
                    reason="complete_hinged_panel_cover",
                    seed_faces=[a, b],
                    face_set=mode,
                    supporting_faces=support,
                    charts=charts,
                    **evidence,
                )
            edge = tuple(sorted(input_vertices[v] for v in set(faces[a]) & set(faces[b])))
            domain = pin_domain(steps, (len(faces[a]), len(faces[b])))
            if domain != FULL_MASK:
                masks[edge] = masks.get(edge, FULL_MASK) & domain
                pin_sources.append(
                    dict(edge=list(edge), face_set=mode, seed_faces=[a, b], mask=domain)
                )
                if not masks[edge]:
                    return dict(
                        excluded=True,
                        reason="no_common_panel_hinge_bin",
                        edge=list(edge),
                        pin_sources=pin_sources,
                        charts=charts,
                    )
    for a, b, rule, steps, support, labels in islice(chart_plans(root_patch), MIRROR_PLANS):
        charts["mirror"] += 1
        evidence = cover("mirror", steps, rule, **MIRROR_BUDGET)
        if evidence:
            return dict(
                excluded=True,
                reason="complete_paired_mirror_cover",
                seed_faces=[a, b],
                marked_vertices=[input_vertices[labels[x]] for x in rule],
                supporting_faces=support,
                charts=charts,
                **evidence,
            )
    report = dict(excluded=False, reason="open_or_unavailable_hinge_charts", charts=charts)
    report.update(
        hinge_pins=[
            dict(edge=list(edge), bins=PIN_BINS, mask=mask) for edge, mask in sorted(masks.items())
        ],
        pin_sources=pin_sources,
    )
    return report


def panel_sets(faces):
    full = list(range(len(faces)))
    yield "full", full
    # Dropping the large faces creates a legitimate subsystem that may expose
    # a different sequence of affinely fixed and three-sphere placements.
    largest = max(map(len, faces))
    smaller = [i for i in full if len(faces[i]) < largest]
    if smaller:
        yield "smaller_faces", smaller


# Outward coordinates and chord tables for the regular faces.
def endpoints(x):
    """Decimal round-trip of these floats still encloses the Arb result."""
    if abs(x) < arb(1e-25):
        return -1e-24, 1e-24
    lo = math.nextafter(float(x.lower()), -math.inf)
    hi = math.nextafter(float(x.upper()), math.inf)
    if not (math.isfinite(lo) and math.isfinite(hi) and arb(lo) <= x and x <= arb(hi)):
        raise ArithmeticError("uncertain polygon interval conversion")
    return lo, hi


@lru_cache(maxsize=None)
@ctx.workprec(120)
def polygon(n):
    xy = [(arb(0), arb(0))]
    for i in range(n - 1):
        angle = arb.pi() * (2 * i) / n
        x, y = xy[-1]
        xy.append((x + angle.cos(), y + angle.sin()))
    return xy


@lru_cache(maxsize=None)
@ctx.workprec(120)
def coefficients(n, a, b, c, x):
    """Affine coordinates of x in three prescribed vertices of a regular polygon."""
    points = polygon(n)

    def diff(i):
        return tuple(k - l for k, l in zip(points[i], points[a]))

    def cross(u, v):
        return u[0] * v[1] - u[1] * v[0]

    u, v, w = diff(b), diff(c), diff(x)
    det = cross(u, v)
    return *endpoints(cross(w, v) / det), *endpoints(cross(u, w) / det)


# One index per distinct prescription. A shared unit edge has code 1.
CHORD_CODES = {
    (n, k): i
    for i, (n, k) in enumerate(((n, k) for n in range(3, 12) for k in range(2, n // 2 + 1)), 2)
}


def chord(n, gap):
    return 1 if gap == 1 else CHORD_CODES[n, gap]


@lru_cache(None)
@ctx.workprec(120)
def chord_table():
    table = [(1.0, 1.0)]
    for n, gap in CHORD_CODES:
        x, y = polygon(n)[gap]
        table.append(endpoints(x * x + y * y))
    return str(len(table)) + "\n" + "".join(f"{lo} {hi}\n" for lo, hi in table)


# Root each patch at the chosen hinge and construct a placement plan.
def oriented(face, a, b):
    i = face.index(a)
    step = 1 if face[(i + 1) % len(face)] == b else -1
    if face[(i + step) % len(face)] != b:
        raise ValueError("Hinge seed vertices must form a boundary edge")
    return [face[(i + step * j) % len(face)] for j in range(len(face))]


def rooted_faces(patch, root, start, end):
    """Traverse edge neighbors in cyclic order from a marked directed face edge."""
    queue = deque([(root, start, end)])
    visited = {root}
    numbering, face_ids, cycles = {}, [], []
    while queue:
        fi, u, v = queue.popleft()
        ring = oriented(patch.faces[fi], u, v)
        face_ids.append(fi)
        cycles.append(tuple(numbering.setdefault(w, len(numbering)) for w in ring))
        for a, b in zip(ring, ring[1:] + ring[:1]):
            for neighbor in patch.edges[tuple(sorted((a, b)))]:
                if neighbor not in visited:
                    visited.add(neighbor)
                    queue.append((neighbor, b, a))
    return tuple(cycles), list(numbering), face_ids


class FacePatch:
    """Incidence and chord data for a chosen subset of faces."""

    def __init__(self, faces, original_indices):
        self.faces = [faces[i] for i in original_indices]
        self.indices = original_indices
        self.face_sets = [set(f) for f in self.faces]
        self.distances = defaultdict(dict)
        self.stars = defaultdict(list)
        self.edges = defaultdict(list)
        self.suppliers = defaultdict(list)
        for fi, face in enumerate(self.faces):
            for i, a in enumerate(face):
                self.stars[a].append(fi)
                self.edges[tuple(sorted((a, face[i - 1])))].append(fi)
                for j, b in enumerate(face[:i]):
                    gap = min(i - j, len(face) - i + j)
                    r = chord(len(face), gap)
                    self.distances[a][b] = self.distances[b][a] = r
                    self.suppliers[min(a, b), max(a, b)].append(fi)

    def score_seed(self, a, b):
        group = self.face_sets[a] | self.face_sets[b]
        inside = sum(len(group & self.distances[v].keys()) for v in group) // 2
        fixed = sum(len(self.faces[i]) * (len(self.faces[i]) - 1) // 2 for i in (a, b)) - 1
        outside = [len(group & d.keys()) for v, d in self.distances.items() if v not in group]
        return (
            inside - fixed,
            max(outside, default=0),
            sum(n >= 3 for n in outside),
            len(group),
        )

    def build(self, a, b):
        u, v = sorted(self.face_sets[a] & self.face_sets[b])
        known = self.face_sets[a] | self.face_sets[b]
        fixed = oriented(self.faces[a], u, v)
        hinged = oriented(self.faces[b], u, v)
        steps = []
        constraints = {a, b}

        def attach(row, checks, attachment=None):
            if attachment is not None:
                constraints.add(attachment)
            pairs = [(row[1], w) for w, _ in checks]
            if row[0] == 3:
                x, y, z = row[2:5]
                pairs += [(row[1], x), (row[1], y), (row[1], z)]
                pairs += [
                    (j, k) for (j, k), code in zip(((x, y), (x, z), (y, z)), row[-3:]) if code
                ]
            for j, k in pairs:
                sources = self.suppliers[min(j, k), max(j, k)]
                if not any(i in constraints for i in sources):
                    constraints.add(sources[0])
            steps.append((row, checks))

        for kind, face in enumerate((fixed, hinged)):
            for j, k in enumerate(face):
                if kind and j < 2:
                    continue
                x, y = polygon(len(face))[j]
                checks = [(t, r) for t, r in self.distances[k].items() if kind and t in fixed[2:]]
                attach([kind, k, *endpoints(x), *endpoints(y)], checks)
        score = 0
        splits = 0
        while True:
            options = []
            for k, dist in self.distances.items():
                anchored = known & dist.keys()
                if k in known or len(anchored) < 3:
                    continue
                fi = next(
                    (i for i in self.stars[k] if len(known & self.face_sets[i]) >= 3),
                    None,
                )
                if fi is not None:
                    face = self.faces[fi]
                    ids = [i for i, w in enumerate(face) if w in known]
                    i, j, l = max(
                        combinations(ids, 3),
                        key=lambda t: (t[1] - t[0]) * (t[2] - t[1]) * (len(face) + t[0] - t[2]),
                    )
                    row = [
                        2,
                        k,
                        face[i],
                        face[j],
                        face[l],
                        *coefficients(len(face), i, j, l, face.index(k)),
                    ]
                    checks = [(w, dist[w]) for w in sorted(anchored - self.face_sets[fi])]
                    priority = 2, len(checks), len(anchored), -k
                else:
                    face_pairs = [
                        self.face_sets[t]
                        for t in self.stars[k]
                        if len(anchored & self.face_sets[t]) >= 2
                    ]

                    def rank(tri):
                        return (
                            sum(y in self.distances[x] for x, y in combinations(tri, 2)),
                            sum(x in f for f in face_pairs for x in tri),
                            tuple(-x for x in tri),
                        )

                    triangle = max(combinations(sorted(anchored), 3), key=rank)
                    x, y, z = sorted(
                        triangle,
                        key=lambda j: -sum(w in self.distances[j] for w in triangle),
                    )
                    row = [
                        3,
                        k,
                        x,
                        y,
                        z,
                        dist[x],
                        dist[y],
                        dist[z],
                        self.distances[x].get(y, 0),
                        self.distances[x].get(z, 0),
                        self.distances[y].get(z, 0),
                    ]
                    checks = [(w, dist[w]) for w in sorted(anchored - set(triangle))]
                    priority = 1, len(checks), sum(bool(r) for r in row[-3:]), -k
                options.append((priority, row, checks, fi))
            if not options:
                break
            _, row, checks, fi = max(options, key=lambda t: t[0])
            attach(row, checks, fi)
            known.add(row[1])
            splits += row[0] == 3
            score += len(checks) / (1 + splits) ** 1.7
        return score, steps, tuple(sorted(self.indices[i] for i in constraints))

    def plans(self, count):
        seeds = set()
        for uses in self.edges.values():
            for a, b in combinations(sorted(uses, reverse=True), 2):
                if len(self.face_sets[a] & self.face_sets[b]) == 2:
                    seeds.add((a, b))
        ranked = sorted(((self.score_seed(a, b), a, b) for a, b in seeds), reverse=True)
        plans = []
        for _, a, b in ranked[: 2 * count]:
            score, steps, supported = self.build(a, b)
            plans.append((score, steps, self.indices[a], self.indices[b], supported))
        return sorted(plans, reverse=True)[:count]


# Mirrored caps provide a second family of plans on the same rooted faces.
def cap_candidates(patch, u, v, tip, base):
    # The two three-sphere anchor triples must be reflection images in the
    # seed frame, with matching squared radii. The first cap touches the tip.
    unit_neighbors = {w for w, r in patch.distances[tip].items() if r == 1}
    candidates = unit_neighbors - set(base) - {tip}
    for x in candidates & patch.distances[u].keys() & patch.distances[base[-1]].keys():
        radii = patch.distances[x][u], patch.distances[x][base[-1]]
        for y in candidates & patch.distances[v].keys() & patch.distances[base[2]].keys():
            if x == y or (patch.distances[y][v], patch.distances[y][base[2]]) != radii:
                continue
            for apex in unit_neighbors & patch.distances[x].keys() & patch.distances[y].keys():
                if apex in {x, y, tip} or apex in base:
                    continue
                if patch.distances[x][apex] == patch.distances[y][apex] == 1:
                    yield (x, y, apex)


def candidate_views(patch):
    # Prefer a local triangle that already distinguishes tip, cap and common
    # neighbor. Both cap choices are tried. Rooted traversal makes all later
    # tie-breaking independent of input labels, face order and cyclic starts.
    triangles = {frozenset(f): i for i, f in enumerate(patch.faces) if len(f) == 3}
    views = {}
    for edge, adjacent in patch.edges.items():
        if len(adjacent) != 2:
            continue
        a, b = sorted(adjacent, key=lambda i: -len(patch.faces[i]))
        if len(patch.faces[a]) < 4 or len(patch.faces[b]) != 3:
            continue
        if patch.face_sets[a] & patch.face_sets[b] != set(edge):
            continue
        u, v = edge
        base = oriented(patch.faces[a], u, v)
        (tip,) = patch.face_sets[b] - {u, v}
        for x, y, apex in cap_candidates(patch, u, v, tip, base):
            for cap, side, other in ((x, u, v), (y, v, u)):
                root = triangles.get(frozenset((tip, apex, cap)))
                if root is None:
                    root, first, second = a, side, other
                else:
                    first, second = tip, apex
                cycles, labels, face_ids = rooted_faces(patch, root, first, second)
                ia, ib = face_ids.index(a), face_ids.index(b)
                key = (-len(base), cycles, ia, ib)
                views.setdefault(key, (cycles, labels, face_ids, ia, ib))
    for key in sorted(views):
        yield views[key]


def chart_plans(patch):
    for cycles, labels, face_ids, a, b in candidate_views(patch):
        working = FacePatch([list(row) for row in cycles], list(range(len(cycles))))
        edge = sorted(working.face_sets[a] & working.face_sets[b])
        u, v = edge
        base = oriented(working.faces[a], u, v)
        (tip,) = working.face_sets[b] - set(edge)
        _, steps, supplying = working.build(a, b)
        spheres = {
            row[1]: (pos, dict(zip(row[2:5], row[5:8])))
            for pos, (row, _) in enumerate(steps)
            if row[0] == 3
        }
        for x, y, apex in sorted(cap_candidates(working, u, v, tip, base)):
            if x not in spheres or y not in spheres or apex not in spheres:
                continue
            if set(spheres[x][1]) != {u, tip, base[-1]} or set(spheres[y][1]) != {
                v,
                tip,
                base[2],
            }:
                continue
            if spheres[apex][1] != {x: 1, y: 1, tip: 1}:
                continue
            if spheres[apex][0] <= max(spheres[x][0], spheres[y][0]):
                continue
            first, second = sorted((x, y), key=lambda w: spheres[w][0])
            yield (
                face_ids[a],
                face_ids[b],
                (first, second, tip, apex),
                steps,
                sorted(face_ids[i] for i in supplying),
                labels,
            )
            break  # A single valid rule suffices for this construction.


# Native evaluation and independent checks of both dyadic partitions.
def program(plan, distance_table=None):
    text = (chord_table() if distance_table is None else distance_table) + f"0 0 0 {len(plan)}\n"
    return text + "".join(
        " ".join(map(str, [*op, len(checks), *(k for p in checks for k in p)])) + "\n"
        for op, checks in plan
    )


_cover_lock = Lock()
_LEAF = struct.Struct("=iiii")


@lru_cache(2)
def native(kind):
    if kind not in ("mirror", "panel"):
        raise ValueError("Expected mirror or panel")
    fn = library(Path(__file__).parent / f"{kind}_cover.cpp", "cover_api.hpp").srp_cover
    fn.argtypes = (
        ctypes.c_char_p,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_char),
        ctypes.POINTER(ctypes.c_longlong),
        ctypes.POINTER(ctypes.c_void_p),
        ctypes.POINTER(ctypes.c_size_t),
    )
    fn.restype = ctypes.c_int
    return fn


def _execute(kind, text, depth, cell_limit, visit_limit, pins=False):
    # A worker keeps two libraries loaded. Each call reinitializes the entire
    # construction program and its point array before evaluating any interval.
    if not 1 <= depth <= 28 or not all(0 < b < 1 << 31 for b in (cell_limit, visit_limit)):
        raise ValueError("invalid panel cover budget")
    fn = native(kind)
    cells, rows, size = ctypes.c_longlong(), ctypes.c_void_p(), ctypes.c_size_t()
    bits = ctypes.create_string_buffer(PIN_BINS) if pins else None
    with _cover_lock:
        code = fn(
            text.encode("ascii"),
            depth,
            cell_limit,
            visit_limit,
            bits,
            ctypes.byref(cells),
            ctypes.byref(rows),
            ctypes.byref(size),
        )
        if code == 2:
            raise ValueError("Invalid native panel program")
        if code not in (0, 1):
            raise RuntimeError("native hinge solver failed")
        if pins:
            if code or set(bits.raw) - {48, 49}:
                raise ValueError("invalid hinge pin response")
            return int(bits.raw[::-1], 2)
        if not code:
            return None
        if not rows.value or not 1 <= size.value <= cells.value <= cell_limit:
            raise ValueError("invalid exhausted chart")
        return cells.value, ctypes.string_at(rows.value, size.value * _LEAF.size)


def cover(
    kind,
    plan,
    rule=None,
    *,
    depth_limit=DEPTH,
    cell_limit=CELL_LIMIT,
    visit_limit=VISIT_LIMIT,
    distance_table=None,
):
    text = program(plan, distance_table)
    if kind == "mirror":
        text = " ".join(map(str, rule)) + "\n" + text
    output = _execute(kind, text, depth_limit, cell_limit, visit_limit)
    if output is None:
        return None
    cells, trace = output
    covered = {-1: 0, 1: 0}
    for sign, depth, k, visits in _LEAF.iter_unpack(trace):
        if (
            sign not in covered
            or not 0 <= depth <= depth_limit
            or not 0 <= k < 1 << depth
            or not 0 < visits <= visit_limit
        ):
            raise ValueError("invalid dyadic leaf")
        width = 1 << (depth_limit - depth)
        if k * width != covered[sign]:
            raise ValueError("incomplete dyadic partition")
        covered[sign] += width
    if any(end != 1 << depth_limit for end in covered.values()):
        raise ValueError("incomplete hinge charts")
    return dict(
        chart_cells=cells,
        depth=depth_limit,
        cell_limit=cell_limit,
        visit_limit=visit_limit,
        plan_sha256=hashlib.sha256(text.encode()).hexdigest(),
        partition_sha256=hashlib.sha256(trace).hexdigest(),
    )


@lru_cache(maxsize=81)
def hinge_coefficients(p, q):
    # Both regular polygons are attached to the same directed unit edge in
    # the native coordinate system. The flanking dot is offset+scale*cos(theta).
    cp, sp = iv.trig(p)
    cq, sq = iv.trig(q)
    endpoints = (*iv.mul(cp, cq), *iv.mul(sp, sq))
    # iv.S=2^52 and these four outward dyadic endpoints have magnitude <=2.
    # Conversion to binary64 is exact and the decimal strings round-trip.
    if any(abs(x) > (1 << 53) for x in endpoints):
        raise ArithmeticError("unexpected hinge coefficient range")
    return " ".join(str(x / iv.S) for x in endpoints) + "\n"


def pin_domain(steps, sizes):
    text = hinge_coefficients(*sizes) + program(steps)
    return _execute("panel", text, PIN_DEPTH, CELL_LIMIT, VISIT_LIMIT, pins=True)
