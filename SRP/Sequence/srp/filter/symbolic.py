"""Exhaust every signed sheet on both closed charts of a single hinge.

Only necessary conditions enter the interval search. Any pending cell on
either chart leaves the plan inconclusive. Replay reconstructs the selected
plan, compiles both charts and repeats the two searches.
"""

import ctypes
import hashlib
import math
from functools import lru_cache
from pathlib import Path

from flint import arb, ctx

from srp.native import library

from . import lifts
from .certificates import fingerprint
from .construction import compile_metric, schedules

FORMAT = "symbolic-single-hinge-taylor-v2"
VERSIONS = {"symbolic-single-hinge-taylor-v1": 1, FORMAT: 2}
DEPTH = 45
PLAN_LIMIT = 3
HEIGHT_LIMIT = 10
CELL_LIMIT = 262144
SIGN_LIMIT = 1500000


def evaluate(faces):
    """Plans, geometry and necessary equations are rebuilt from the supplied cycles."""
    original = [list(f) for f in faces]
    # Limit the cost of compiling large one-hinge plans.
    if len({v for f in original for v in f}) > 64:
        return dict(excluded=False, reason="symbolic_vertex_limit", attempts=0)
    normalized, plans = schedules(original)
    for rank, plan in enumerate(plans[:PLAN_LIMIT]):
        details = exhaust(normalized, plan)
        if details is not None:
            proof = dict(
                format=FORMAT,
                faces_sha256=fingerprint(original),
                plan_rank=rank,
                base_face=plan["face"],
                hinge=plan["seed_folds"][0],
                depth=DEPTH,
                cell_limit=CELL_LIMIT,
                sign_limit=SIGN_LIMIT,
                **details,
            )
            return dict(
                excluded=True, reason="symbolic_one_hinge_chart_exhausted", certificate=proof
            )
    return dict(
        excluded=False, reason="symbolic_cover_inconclusive", attempts=min(len(plans), PLAN_LIMIT)
    )


def replay(faces, proof):
    version = VERSIONS.get(proof.get("format"))
    if version is None or type(proof.get("plan_rank")) is not int:
        return False
    original = [list(f) for f in faces]
    if fingerprint(original) != proof.get("faces_sha256"):
        return False
    rank = proof["plan_rank"]
    if not 0 <= rank < PLAN_LIMIT:
        return False
    normalized, plans = schedules(original)
    if rank >= len(plans):
        return False
    plan = plans[rank]
    if (
        proof.get("hinge") != plan["seed_folds"][0]
        or proof.get("base_face") != plan["face"]
        or (proof.get("depth"), proof.get("cell_limit"), proof.get("sign_limit"))
        != (DEPTH, CELL_LIMIT, SIGN_LIMIT)
    ):
        return False
    details = exhaust(normalized, plan, version=version)
    return details is not None and all(value == proof.get(k) for k, value in details.items())


def exhaust(faces, plan, *, version=2):
    model, gram_tests = compile_plan(faces, plan)
    charts = []
    for chart in (0, 1):
        program, stats = compile_chart(model, chart, faces, plan)
        tally = run_chart(program, chart, CELL_LIMIT, SIGN_LIMIT, version=version)
        if tally["pending_cells"]:
            return None
        charts.append(
            dict(
                chart=chart,
                graph_sha256=hashlib.sha256(program.encode()).hexdigest(),
                work=tally,
                **stats,
            )
        )
    return dict(charts=charts, gram_tests=gram_tests)


def compile_plan(faces, plan):
    model = compile_metric(faces, plan)
    if "face_chord_gates" not in model:
        model = lifts.reflect(model, faces)
    return lifts.add_gram_conditions(model, faces)


def compile_chart(model, chart, faces, plan):
    accepted = lifts.eligible(model, faces, plan) if chart == 1 else []
    if accepted:
        try:
            model = lifts.rewrite(model, accepted)
        except ValueError:
            # An overlapping coordinate gate can prevent simultaneous rewrites.
            # Screen the original chart in that case.
            accepted = []
    program, info = compile_prefix(model, HEIGHT_LIMIT)
    return program, dict(
        gates=info["scalar_gates"],
        tests=info["necessary_tests"],
        heights=info["heights"],
        normalized_lifts=[r for _, r in accepted],
    )


# Select a necessary prefix of the circuit and enclose its constants.


def compile_prefix(model, max_heights):
    """Select live gates for the early closing distances."""
    nodes = model["nodes"]
    heights = model["heights"][:max_heights]
    depth = {}
    by_node = {h["node"]: j + 1 for j, h in enumerate(model["heights"])}
    for i, (op, *args) in enumerate(nodes):
        if op in ("+", "-", "*", "/"):
            depth[i] = max(depth[x] for x in args)
        elif op == "var" and i in by_node:
            depth[i] = by_node[i]
        elif op in ("int", "seedcos", "seedsin") or op == "var" and args[0].startswith("corner_"):
            depth[i] = 0
        else:
            raise ValueError("Unexpected gate in signed fold circuit")
    tests = set()
    for r in model["closures"]:
        if r["kind"] not in ("fourth_neighbor", "joining_distance"):
            continue
        if max(depth[r["lhs"]], depth[r["rhs"]]) <= len(heights):
            tests.add((1, r["lhs"], r["rhs"]))
        if "signed" in r and depth[r["signed"]] <= len(heights):
            tests.add((1, r["signed"], 0))
        if "norm" in r and depth[r["norm"]] <= len(heights):
            # Independently necessary fourth-neighbor eliminant on all height signs.
            if nodes[0] != ["int", 0] and nodes[0] != ("int", 0):
                raise ValueError("Missing zero gate")
            tests.add((1, r["norm"], 0))
    for typ, a, b in model["assertions"]:
        if typ in (">", "=", ">=") and max(depth[a], depth[b]) <= len(heights):
            tests.add(({">": 0, "=": 1, ">=": 2}[typ], a, b))
    live = set()
    todo = [i for _, a, b in tests for i in (a, b)]
    for h in heights:
        if depth[h["radicand"]] >= by_node[h["node"]]:
            raise ValueError("Height depends on its own or a later sign")
        todo.extend([h["radicand"], h["node"]])
    while todo:
        i = todo.pop()
        if i in live:
            continue
        live.add(i)
        op, *args = nodes[i]
        if op in ("+", "-", "*", "/"):
            todo.extend(args)
    if not live:
        live.add(0)  # The vacuous prefix keeps the entire chart.
    key = {i: j for j, i in enumerate(sorted(live))}
    lines = [f"{len(model['seed_edges'])} {len(live)} {len(heights)}"]
    ops = {"+": 3, "-": 4, "*": 5, "/": 6}
    with ctx.workprec(192):
        for i in sorted(live):
            op, *args = nodes[i]
            a = b = 0
            lo = hi = 0.0
            if op == "int":
                code = 0
                lo, hi = bounds(arb(args[0]))
            elif op in ("seedcos", "seedsin"):
                code = 1 if op == "seedcos" else 2
                a = args[0]
            elif op == "var" and i in by_node:
                code = 7
            elif op == "var":
                code = 0
                size = int(args[0][7:])
                lo, hi = bounds(1 / (arb.pi() / size).tan())
            else:
                code = ops[op]
                a, b = [key[j] for j in args]
            lines.append(f"{code} {a} {b} {depth[i]} {lo:.17g} {hi:.17g}")
    lines.extend(f"{key[h['node']]} {key[h['radicand']]}" for h in heights)
    lines.append(str(len(tests)))
    lines.extend(
        f"{max(depth[a], depth[b])} {cmp} {key[a]} {key[b]}" for cmp, a, b in sorted(tests)
    )
    return "\n".join(lines) + "\n", dict(
        heights=len(heights),
        scalar_gates=len(live),
        necessary_tests=len(tests),
    )


def bounds(x):
    # Compare the binary64 endpoints back to Arb. Conversion alone does not certify a bound.
    if not x.is_finite():
        raise ArithmeticError("Nonfinite Arb constant")
    lo, hi = float(x.lower()), float(x.upper())
    while math.isfinite(lo) and not arb(lo) <= x:
        lo = math.nextafter(lo, -math.inf)
    while math.isfinite(hi) and not arb(hi) >= x:
        hi = math.nextafter(hi, math.inf)
    if not math.isfinite(lo) or not math.isfinite(hi):
        raise ArithmeticError("Constant does not have finite binary64 bounds")
    return lo, hi


# Check the cover produced by the Taylor interval kernel.


def run_chart(program, chart, cell_limit, sign_limit, *, version=2):
    """Check a closed chart in the worker, with all pending cells retained."""
    if (
        chart not in (0, 1)
        or version not in (1, 2)
        or "\0" in program
        or not all(0 < n < 1 << 63 for n in (cell_limit, sign_limit))
    ):
        raise ValueError("Invalid one-hinge chart or budget")
    fields = (
        "visited",
        "excluded_cells",
        "subdivided_cells",
        "pending_cells",
        "height_bound_evaluations",
        "taylor_tightenings",
        "covered_units",
    )
    stats = (ctypes.c_uint64 * len(fields))()
    rc = native()(program.encode("ascii"), chart, DEPTH, version, sign_limit, cell_limit, stats)
    if rc == 3:
        raise ArithmeticError("Unreliable floating-point interval evaluation")
    if rc:
        raise ValueError("Invalid one-hinge program or inconsistent cover")
    tally = dict(zip(fields, stats))
    if (
        not 1 <= tally["visited"] <= cell_limit
        or 1 + tally["subdivided_cells"] != tally["pending_cells"] + tally["excluded_cells"]
        or (tally["pending_cells"] == 0) != (tally["covered_units"] == 1 << DEPTH)
    ):
        raise ValueError("Inconsistent one-hinge interval cover")
    return tally


@lru_cache(maxsize=1)
def native():
    fn = library(Path(__file__).parent / "taylor_screen.cpp", "interval_kernel.hpp").srp_symbolic
    fn.argtypes = (
        ctypes.c_char_p,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_uint64,
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint64),
    )
    fn.restype = ctypes.c_int
    return fn
