"""A single complete walk per map. Each retained cell gets the same exact projection."""
from fractions import Fraction
from itertools import combinations
from math import inf
from time import monotonic

import runtime
import exact_extension
import precompile_interval as interval
from flint import ctx
from one_parameter import geometry
from closure_compiler_durable import compile_seed, sub, dot, cross

A = runtime.A


class FamilyFound(Exception):
    """An open arc was proved admissible. A finite answer would be unsound."""


def interval_pass(faces, plan, seed, depth):
    """Partition both closed charts, without reflecting cells or dropping pending signs."""
    if depth < 0:
        raise ValueError("Negative subdivision depth")
    prepared = None
    if depth:
        prepared = interval.prepare(faces, plan, seed, inf, runtime=runtime,
                                    binding={"method": "swift-one-v1"})
        interval.validate_prepared(prepared)
    leaves = []
    for chart in ("direct", "reciprocal"):
        stack = [(Fraction(-1), Fraction(1), 0)]
        while stack:
            lo, hi, level = stack.pop()
            excluded = False
            if prepared:
                data = interval._evaluate_cell(prepared, chart, [lo, hi], inf, max_nodes=128)
                excluded = data["excluded"]
                if not excluded and level < depth:
                    mid = (lo + hi) / 2
                    stack.extend([(mid, hi, level + 1), (lo, mid, level + 1)])
                    continue
            leaves.append(dict(chart=chart, lo=str(lo), hi=str(hi), excluded=excluded))
    for chart in ("direct", "reciprocal"):
        left = Fraction(-1)
        for cell in leaves:
            if cell["chart"] == chart:
                if Fraction(cell["lo"]) != left or Fraction(cell["hi"]) <= left:
                    raise ArithmeticError("Gap or overlap in chart")
                left = Fraction(cell["hi"])
        if left != 1:
            raise ArithmeticError("Incomplete angular cover")
    return leaves, prepared


def excludes_root(prepared, t):
    """Use the entire interval checker on an outward enclosure of a single root."""
    if t is None:
        chart, endpoints = "reciprocal", [0,0]
    elif t == 1 or t == -1:
        chart, endpoints = "direct", [t.sign()] * 2
    else:
        chart, ball = "direct", geometry.enclosure(t)
        if ball < -1 or ball > 1:
            chart, ball = "reciprocal", 1/ball
        endpoints = interval._bounds(ball)
        if Fraction(endpoints[0]) < -1 or Fraction(endpoints[1]) > 1:
            return False
    answer = interval._evaluate_cell(prepared, chart, endpoints, inf, max_nodes=128)
    return answer["excluded"]


def retained(leaves, t):
    """Infinity is u=0 in the reciprocal chart. Both charts include the seams."""
    for chart in ("direct", "reciprocal"):
        if chart == "direct":
            if t is None:
                continue
            x = t
        else:
            if t is not None and not t:
                continue
            x = A(0) if t is None else 1/t
        if (x + 1).sign() < 0 or (x - 1).sign() > 0:
            continue
        for cell in leaves:
            if cell["excluded"] or cell["chart"] != chart:
                continue
            if (x-Fraction(cell["lo"])).sign() >= 0 and (x-Fraction(cell["hi"])).sign() <= 0:
                return True
    return False


def rational_between(lo, hi):
    """Find a small exact rational, including on a very narrow or unbounded arc."""
    if lo is not None and hi is not None:
        import algebraic
        import ctypes
        compare = algebraic.bind("qqbar_cmp_re",[algebraic.ptr,algebraic.ptr],ctypes.c_int)
        if compare(lo.p,hi.p) >= 0:
            raise ArithmeticError("Unordered or repeated cuts")
    if (lo is None or lo.sign() < 0) and (hi is None or hi.sign() > 0):
        return Fraction(0)
    bits = 64
    while True:
        with ctx.workprec(bits):
            a = None if lo is None else Fraction(str(geometry.enclosure(lo).upper().fmpq()))
            b = None if hi is None else Fraction(str(geometry.enclosure(hi).lower().fmpq()))
        if a is None:
            q = Fraction(b.__floor__()-1)
        elif b is None:
            q = Fraction(a.__ceil__()+1)
        elif b > a:
            d = 1
            while (b-a)*d <= 1:
                d *= 2
            q = Fraction((a*d).__floor__()+1, d)
        else:
            bits *= 2
            continue
        if (lo is None or (lo-q).sign() < 0) and (hi is None or (hi-q).sign() > 0):
            return q
        raise ArithmeticError("Sample outside open interval")


def metric_poses(faces, plan, seed, t):
    """Start over at the original parameter, even at a pole of a reduced expression."""
    try:
        p = exact_extension.initial(faces, plan, seed, [plan["hinge"]], t)
        runtime._check(faces, p)
    except runtime.Excluded:
        return
    stack = [(0, p)]
    while stack:
        index, p = stack.pop()
        if index == len(plan["steps"]):
            if set(p) != set(plan["reached"]):
                raise ArithmeticError("Incomplete point reconstruction")
            yield p
            continue
        try:
            children = runtime.children(faces, p, plan["steps"][index])
        except runtime.Excluded:
            continue
        stack.extend((index+1, child) for child in reversed(children))


def plane_events(T, faces, points):
    # The compiler uses a fixed nonsingular diagonal coordinate change.
    # Plane incidence is unchanged. Avoid explicit rational normalizations.
    rows = []
    for f in faces:
        a,b,c = (points[v] for v in f[:3])
        n = cross(sub(b,a), sub(c,a))
        rows.append((*n, -dot(n,a)))
    minors = {}
    def minor(i, j, a, b):
        key = i,j,a,b
        if key not in minors:
            minors[key] = rows[i][a]*rows[j][b] - rows[i][b]*rows[j][a]
        return minors[key]
    count = 0
    sets = list(map(set, faces))
    for i,j,k,l in combinations(range(len(rows)),4):
        if sets[i] & sets[j] & sets[k] & sets[l]:
            continue
        d = T.element(0)
        for a,b in combinations(range(4),2):
            c,e = sorted({0,1,2,3}-{a,b})
            term = minor(i,j,a,b)*minor(k,l,c,e)
            d = d + term if (a+b)%2 else d - term
        if d:
            T.cut(d)
            count += 1
    return count


def samples(roots):
    ends = [None, *roots, None]
    for a,b in zip(ends, ends[1:]):
        yield rational_between(a,b)


def arc_cover(T, faces, plan, seed, p, bank, report):
    """Certify the isolation promise instead of suppressing surviving real arcs."""
    if T.alive:
        if set(p) != set(plan["reached"]):
            raise ArithmeticError("Symbolic walk ended early with a live sheet")
        # Exact extension drops repeated labels. Its branch count must not
        # change at an unrecorded isolated coincidence.
        prescribed = runtime._req(faces)
        for i,j in combinations(sorted(p),2):
            if (i,j) not in prescribed:
                d = sub(p[i],p[j])
                T.require_nonzero(dot(d,d))
                if not T.alive:
                    break
    roots = T.real_roots()
    report.update(complex_words=T.count, metric_samples=[], plane_tests=0, geometry_samples=[])
    if not T.alive:
        report["arc_proof"] = "zero simultaneous count"
        return roots
    for q in samples(roots):
        # One successful sample triggers the plane calculation over ALL sheets.
        report["metric_samples"].append(str(q))
        if next(metric_poses(faces, plan, seed, A(q)), None) is not None:
            break
    else:
        report["arc_proof"] = "no real distinct metric branch"
        return roots
    report["plane_tests"] = plane_events(T, faces, p)
    roots = T.real_roots()
    for q in samples(roots):
        poses = 0
        for points in metric_poses(faces, plan, seed, A(q)):
            poses += 1
            if bank.accepts(points):
                raise FamilyFound(f"Admissible open arc at t={q}")
        report["geometry_samples"].append(dict(sample=str(q), placements=poses))
    report["arc_proof"] = "constant plane ranks and no admissible open branch"
    return roots


def solve_seed(faces, plan, seed, bank, depth, progress):
    start = monotonic()
    leaves, prepared = interval_pass(faces, plan, seed, depth)
    pending = sum(not c["excluded"] for c in leaves)
    report = dict(cells=leaves, retained=pending, parameters=[])
    progress("interval", pending, len(leaves))
    if not pending:
        report["arc_proof"] = "both closed charts excluded"
        return report
    T,K,p,construction,closures = compile_seed(faces, plan, seed, inf,
                                               event_mode=True, progress=progress)
    report.update(closures=closures, heights=len(T.relations), construction=construction)
    progress("project", len(T.relations), T.count)
    roots = arc_cover(T, faces, plan, seed, p, bank, report)
    report["polynomial_ascending"] = list(map(str,T.polynomial()))
    progress("reconstruct", len(roots), report["arc_proof"])
    # t=+/-1 are chart joins, t=infinity is omitted by the affine compiler.
    candidates = list(roots)
    for seam in (-1,1):
        if not any(t == seam for t in candidates):
            candidates.append(A(seam))
    candidates.append(None)
    req = geometry.requirements(faces)
    # Reflection in the fixed seed plane sends t to -t. Use it only
    # for actual paired candidates, and only after handling the first.
    mirror = all(not point[2] for point in seed.values()) and plan["hinge"]["kind"]=="hinge"
    seen = set()
    for t in candidates:
        row = dict(t="infinity" if t is None else t.text())
        report["parameters"].append(row)
        if mirror and t is not None:
            if (-t).text() in seen:
                row.update(proof="seed plane reflection", represented_by=(-t).text())
                continue
            seen.add(t.text())
        if not retained(leaves, t):
            row["proof"] = "excluded angular cell"
            continue
        if depth:
            ball = dict(infinity=True) if t is None else dict(t=geometry.enclosure(t))
            initial, why = geometry.initial(faces, plan, seed, construction, ball)
            check = why or geometry.extend(initial, req, inf, max_nodes=128, faces=faces)
            if check["excluded"]:
                row["proof"] = "interval reconstruction"
                continue
            if excludes_root(prepared, t):
                row["proof"] = "interval geometry at root"
                continue
        count = accepted = 0
        progress("lift",len(report["parameters"]),len(candidates),
                 "infinity" if t is None else t.degree())
        for points in metric_poses(faces, plan, seed, t):
            count += 1
            accepted += int(bank.add(points))
        row.update(proof="exact walk", placements=count, admissible=accepted)
    report["seconds"] = monotonic()-start
    return report
