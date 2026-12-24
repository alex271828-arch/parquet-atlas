"""Certify an entire one-angle map by a finite cover of the parameter circle.

Each attempt covers the original domain independently. A traversal with even
one unresolved cell proves nothing about completeness, irrespective of how
many individual roots it found.
"""

import ctypes as C
import json
import math
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from srp.exact.algebraic import A, arb_of, chord, sine
from srp.native import build

from .geometry import Geometry, polygon
from .hinges import Unresolved


def solve(surface):
    """Return EMPTY, COMPLETE with exact coordinates, or OPEN."""
    attempts = []
    report = dict(
        status="OPEN",
        reason="no one-circle walk",
        realizations=[],
        certificate={},
        attempts=attempts,
        global_search_complete=False,
        proper_count=None,
    )
    for index, plan, limit in _schedule(plans(surface), attempts):
        attempt = dict(
            base=plan.fi, seeds=[plan.seed], closed=False, walk_index=index, node_limit=limit
        )
        attempts.append(attempt)
        try:
            walk = Walk(plan)
            program = plan.program()
            closed, stats = search(program, limit, walk.terminal)
            if walk.isolator:
                stats.update(
                    isolated_roots=len(walk.roots),
                    forced_collisions=walk.isolator.collision_exclusions,
                )
            attempt.update(coverage=stats, checks=dict(walk.decisions))
            if not closed:
                report["reason"] = (
                    "walk visit limit"
                    if stats.get("work_limit")
                    else "unresolved terminal or singular anchors"
                )
                continue
            # Each of the two quarter circles is a full binary tree.
            if (
                stats["unresolved"]
                or 2 * stats["closed_cells"] != stats["cells"] + 2
                or sum(walk.decisions.values()) != stats["terminals"]
            ):
                raise ArithmeticError("Incomplete angular subdivision")
            items = walk.geometry.representatives() if walk.geometry else []
            proof = dict(
                walk=plan.description(),
                program_sha256=sha256(program.encode("ascii")).hexdigest(),
                coverage=stats,
                terminal_checks=dict(walk.decisions),
                terminal_sha256=walk.trace.hexdigest(),
            )
            attempt["closed"] = True
            report.update(
                status="COMPLETE" if items else "EMPTY",
                global_search_complete=True,
                proper_count=len(items),
                realizations=items,
                certificate=proof,
                reason="all branches certified",
            )
            break
        except (ArithmeticError, Unresolved) as error:
            attempt["error"] = report["reason"] = str(error)
    return report


class Walk:
    """Resolve terminal boxes in one fixed frame, caching certified roots only."""

    def __init__(self, plan):
        self.plan = plan
        self.geometry = self.isolator = None
        self.roots = {}
        self.trace = sha256()
        self.decisions = Counter()

    def terminal(self, box, signs, quadrant, depth, x):
        model = self.plan.model
        if self.isolator is None:
            from .isolation import Isolator

            self.isolator = Isolator(model.faces, self.plan.fixed)
        bounds = [
            [(box[t], box[t + 1]) for t in range(6 * v, 6 * v + 6, 2)] for v in range(model.n)
        ]
        verdict, points = self.isolator.classify(bounds)
        if verdict == "ROOT":
            if self.geometry is None:
                self.geometry = Geometry(model.surface)
            if id(points) not in self.roots:
                field = self.isolator.field_of(points)
                admissible = self.geometry.submit(points, field)
                self.roots[id(points)] = (points, admissible)
                if admissible:
                    self.isolator.register(self.geometry.images(points, list(self.plan.fixed)))
            verdict = "admissible" if self.roots[id(points)][1] else "improper"
        if verdict not in {"admissible", "improper", "EMPTY", "EQUIVALENT", "UNKNOWN"}:
            raise ArithmeticError("Unknown terminal result")
        self.decisions[verdict] += 1
        # The transcript reserves a second cell index. A circle has only one.
        entry = [quadrant, depth, x, 0, signs[: model.n], verdict]
        self.trace.update(json.dumps(entry, separators=(",", ":")).encode())
        return int(verdict != "UNKNOWN")


def _schedule(sequence, attempts):
    """Try distinct base frames. Increase budgets only on truncated attempts."""
    pending = _diverse(sequence)
    for budget, allowance in ((1_500_000, 80_000), (2_000_000, 500_000), (2_500_000, 1_250_000)):
        retry = []
        for index, plan in pending:
            limit = 200_000 if not attempts else allowance
            if budget < limit:
                break
            yield index, plan, limit
            stats = attempts[-1].get("coverage", {})
            budget -= stats.get("nodes", limit)
            if stats.get("work_limit"):
                retry.append((index, plan))
        pending = retry


def _diverse(sequence):
    """Keep the first walk, then prefer other bases in the fully ranked tail."""
    indexed = enumerate(sequence)
    first = next(indexed, None)
    if first is None:
        return
    yield first
    seen = {first[1].fi}
    repeated = []
    for index, plan in sorted(indexed, key=lambda pair: (pair[0] < 8, pair[0])):
        if plan.fi in seen:
            repeated.append((index, plan))
        else:
            seen.add(plan.fi)
            yield index, plan
    yield from repeated


# Walk construction. Chord lengths are squared. Integer masks encode the
# placed vertices and the known chords available for the next step.


def plans(surface):
    """Prefer large bases and few independent sphere signs.

    The initial eight openings are ranked separately so successful first
    attempts do not require constructing a program for every base face.
    """
    model = ChordGraph(surface)
    openings = sorted(model.openings(), key=lambda entry: -len(model.faces[entry[0]]))
    for group in (openings[:8], openings[8:]):
        yield from sorted((model.build(*op) for op in group), key=lambda p: p.score)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


@lru_cache(None)
def affine(n, a, b, c, v):
    # Ratios of oriented areas. Each area is proportional to the
    # product of the three signed half-angle sines on the circumcircle.
    def weight(j, k):
        return (sine(v - a, n) * sine(k - v, n)) / (sine(j - a, n) * sine(k - j, n))

    return weight(b, c), weight(c, b)


def interval(a):
    if a == 0 or a == 1:
        return (float(a),) * 2
    b = arb_of(a, 144)
    return (
        math.nextafter(float(b.lower()), -math.inf),
        math.nextafter(float(b.upper()), math.inf),
    )


class ChordGraph:
    """All cofacial distances used to extend and check a partial placement."""

    def __init__(self, surface):
        self.surface = surface
        self.faces = surface.faces
        self.n = surface.n
        self.all = (1 << self.n) - 1
        self.stars = defaultdict(list)
        self.masks = []
        self.radii = [A(0), A(1)]
        self._circle = {}
        self.d = [[0] * self.n for _ in range(self.n)]
        self.adj = [0] * self.n
        for fi, f in enumerate(self.faces):
            self.masks.append(sum(1 << v for v in f))
            for j, v in enumerate(f):
                self.stars[v].append(fi)
                for i, w in enumerate(f[:j]):
                    r = chord(len(f), min(j - i, len(f) + i - j))
                    if r not in self.radii:
                        self.radii.append(r)
                    code = self.radii.index(r)
                    if self.d[v][w] not in (0, code):
                        raise ValueError("conflicting face chords")
                    self.d[v][w] = self.d[w][v] = code
                    self.adj[v] |= 1 << w
                    self.adj[w] |= 1 << v

    def close(self, s):
        while True:
            old = s
            for v in bits(self.all ^ s):
                if (self.adj[v] & s).bit_count() >= 3:
                    s |= 1 << v
            if s == old:
                return s

    def openings(self):
        """A seed needs two fixed anchors and a nondegenerate reference triangle.

        Closing all the finite placements first cannot prevent a one-seed
        plan. Try a seed only if the remaining labels then close.
        """
        for fi, face in enumerate(self.masks):
            placed = self.close(face)
            for v in bits(self.all ^ placed):
                pair = self.adj[v] & placed
                if pair.bit_count() != 2:
                    continue
                a, b = bits(pair)
                if not self.d[a][b]:
                    continue
                anchors = placed & self.adj[a] & self.adj[b]
                if not any(self.circle(v, a, b, c) for c in bits(anchors)):
                    continue
                if self.close(placed | (1 << v)) == self.all:
                    yield fi, v

    def circle(self, v, a, b, c):
        code = tuple(self.d[x][y] for x, y in ((a, b), (a, c), (b, c), (a, v), (b, v)))
        cache = self._circle
        if code not in cache:
            uu, vv, bc, r, s = (self.radii[i] for i in code)
            uv = (uu + vv - bc) / 2
            g = uu * vv - uv * uv
            x = (r + uu - s) / (2 * uu)
            h = r - x * x * uu
            cache[code] = (
                (x, (h * uu / g).sqrt(), -uv / uu, (h / g).sqrt())
                if min(h.sign(), g.sign()) > 0
                else None
            )
        return cache[code]

    def step(self, v, s, level):
        known = self.adj[v] & s
        if known.bit_count() < 3:
            return None
        # Place a regular face affinely as soon as three of its points are fixed.
        for fi in self.stars[v]:
            mask = self.masks[fi] & s
            if mask.bit_count() >= 3:
                f = self.faces[fi]
                a, b, c = sorted(bits(mask), key=lambda w: level[w])[:3]
                params = (len(f), *(f.index(w) for w in (a, b, c, v)))
                return (0, max(level[a], level[b], level[c]) + 1, -known.bit_count(), v), (
                    2,
                    v,
                    a,
                    b,
                    c,
                    params,
                )
        d = self.d
        choices = []
        for tri in combinations(bits(known), 3):
            a, b, c = sorted(tri, key=lambda w: -sum(d[w][x] == 1 for x in tri))
            params = (d[v][a], d[v][b], d[v][c], d[a][b], d[a][c], d[b][c])
            # If a previous vertex solves the same three radii, only its
            # reflection can be new. In particular avoid division by the
            # small separation of opposite tips of a near-folded fan.
            other = -1
            for w in bits(self.adj[a] & self.adj[b] & self.adj[c] & s):
                if all(d[w][x] == d[v][x] for x in tri):
                    other = w
                    break
            tied = sum(bool(t) for t in params[3:])
            special = other >= 0 and params[:5] == (1, 1, 1, 1, 1)
            cost = 1 if special else 2 if tied == 3 else 3 if other >= 0 else 4
            depth = max(level[x] for x in tri) + cost
            score = (cost, depth, -tied, sum(level[x] for x in tri), a, b, c)
            choices.append((score, (3, v, a, b, c, (*params, other))))
        score, op = min(choices)
        return (1 if score[0] == 1 else 2, score[1], -known.bit_count(), v), op

    def build(self, fi, seed):
        f = self.faces[fi]
        fixed = dict(zip(f, polygon(len(f))))
        ops = [(9, v, 0, 0, 0, xyz[:2]) for v, xyz in fixed.items()]
        s = self.masks[fi]
        level = {v: 0 for v in f}
        while s != self.all:
            options = [step for v in bits(self.all ^ s) if (step := self.step(v, s, level))]
            if options:
                score, op = min(options, key=lambda x: x[0])
                v = op[1]
                level[v] = score[1]
            else:
                if s & (1 << seed):
                    raise ArithmeticError("Invalid one-circle plan")
                v = seed
                a, b = bits(self.adj[v] & s)
                c = min(
                    (w for w in bits(s & self.adj[a] & self.adj[b]) if self.circle(v, a, b, w)),
                    key=level.get,
                )
                op = (12, v, a, b, c, self.circle(v, a, b, c))
                level[v] = max(level[a], level[b], level[c]) + 1
            s |= 1 << v
            ops.append(op)
        return Plan(self, fi, seed, fixed, ops, level)


class Plan:
    """A checked walk program.

    The operation numbers in the certificate identify a fixed base vertex (9),
    a circle (12), an affine completion of a regular face (2), or a three-sphere
    intersection (3). Each step is followed by its prescribed chord checks.
    """

    def __init__(self, model, fi, seed, fixed, ops, level):
        self.model, self.fi, self.fixed = model, fi, fixed
        self.seed, self.ops = seed, ops
        self.score = (
            sum(op[0] == 3 and op[-1][-1] < 0 for op in ops),
            max(level.values()),
            sum(level.values()),
            -len(fixed),
            fi,
            seed,
        )

    def description(self):
        return {
            "base": self.fi,
            "seeds": [self.seed],
            "steps": [
                [t, v, a, b, c, *([p[-1]] if t == 3 else [])] for t, v, a, b, c, p in self.ops
            ],
        }

    def program(self):
        model = self.model
        rows = []

        def emit(*items):
            rows.append(" ".join(map(str, items)))

        emit(model.n, 1, len(model.radii) - 1)
        for value in model.radii[1:]:
            emit(*interval(value))
        placed = set()
        for t, v, a, b, c, p in self.ops:
            if t == 2:
                p = affine(*p)
            args = p if t == 3 else [z for x in p for z in interval(x)]
            # Cross-check every cofacial chord to a previously placed vertex.
            checks = [(w, r) for w, r in enumerate(model.d[v]) if r and w in placed]
            emit(t, v, a, b, c, *args, len(checks), *(x for pair in checks for x in pair))
            placed.add(v)
        emit(len(model.faces))
        for f in model.faces:
            emit(len(f), *f)
        return "\n".join(rows) + "\n"


# The native search proves exclusions by outward-rounded subdivision.
# Every surviving terminal requires a separate Cartesian decision.

Terminal = C.CFUNCTYPE(
    C.c_int, C.POINTER(C.c_double), C.POINTER(C.c_int), C.c_int, C.c_int, C.c_int
)
COUNTERS = (
    "cells",
    "nodes",
    "terminals",
    "closed_cells",
    "unresolved",
    "arc_crossings",
    "edge_piercings",
    "chain_crossings",
    "fold_crossings",
)


@lru_cache(maxsize=1)
def _kernel():
    source = Path(__file__).with_name("walk.cpp")
    path = build(source, "interval.hpp", shared=True, flags=("-Wall",))
    search = C.CDLL(str(path)).srp_angle_search
    search.argtypes = [C.c_char_p, Terminal, C.POINTER(C.c_uint64), C.c_uint64]
    search.restype = C.c_int
    return search


def search(program, limit, callback):
    """Run one bounded traversal. Callback exceptions never close a cell."""
    if not 0 < limit < 2**64:
        raise ValueError("Invalid visit limit")
    counts = (C.c_uint64 * len(COUNTERS))()
    errors = []

    def safe(*args):
        try:
            return callback(*args)
        except BaseException as exc:
            errors.append(exc)
            return -1

    status = _kernel()(program.encode("ascii"), Terminal(safe), counts, limit)
    if errors:
        raise errors[0]
    if status == 6:
        raise ArithmeticError("Interval search requires nearest rounding and gradual underflow")
    if status == 5 and counts[1] == limit:
        # The search stopped before a full tree was constructed. Never
        # interpret the number of unresolved leaves in a partial tree.
        return False, dict(zip(COUNTERS, counts), work_limit=1)
    if status not in (0, 1):
        raise ArithmeticError("interval kernel could not verify a step")
    coverage = dict(zip(COUNTERS, counts))
    if status == 0 and (not coverage["cells"] or coverage["unresolved"]):
        raise ArithmeticError("inconsistent interval coverage")
    return status == 0, coverage
