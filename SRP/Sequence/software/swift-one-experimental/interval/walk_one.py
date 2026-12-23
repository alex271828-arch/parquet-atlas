"""Deterministic Tor plans with Swift One's interval kernel.

Use a separate process per worker. Every plan covers the original input
independently. No partial tree or candidate list closes a later plan.
"""

# ruff: noqa: E402
from copy import copy
from itertools import islice
from hashlib import sha256
from math import inf
from pathlib import Path
import sys
from time import monotonic

HERE = Path(__file__).resolve().parent
TOR = (HERE.parents[1] / "tor-1.0").resolve()
# Tor's solver imports native by its bare module name. Bind the extension
# first, and fail explicitly on an incompatible interpreter import order.
sys.path[:0] = [str(HERE), str(TOR)]
import native

if Path(native.__file__).resolve() != HERE / "native.py":
    raise ImportError("Import walk_one before loading another native module")
import solver
import tangency
import fold_square
import project
import height_field
import kernel_point

kernel_point.G._closed_kernel = kernel_point.strict
height_field.install()
if Path(solver.__file__).resolve() != TOR / "solver.py" or solver.search is not native.search:
    raise ImportError("Expected Tor 1.0 with the Swift One interval kernel")


def plans(faces):
    """Prefer the central square of a strip, then Tor's ordinary order."""
    oriented = solver.orient_faces([list(f) for f in faces])
    model = solver.Map(oriented)
    k, openings = model.openings(inf)
    if k != 1:
        raise ValueError("Expected a one-circle map according to the distance planner")
    openings.sort(key=lambda entry: -len(oriented[entry[0]]))
    # A square strip has a frame in its middle face which treats the
    # two wings symmetrically, with lower-degree in-plane coordinates.
    if next(fold_square._pairs(oriented), None):

        def neighbors(i):
            a = set(oriented[i])
            return sum(len(f) == 4 and len(a.intersection(f)) == 2 for f in oriented)

        first = max(range(len(oriented)), key=lambda i: (len(oriented[i]) == 4, neighbors(i)))
        head = [op for op in openings if op[0] == first]
        openings = [op for op in openings if op[0] != first]
        yield from sorted((model.build(*op) for op in head), key=lambda p: p.score)
    for group in (openings[:8], openings[8:]):
        yield from sorted((model.build(*op) for op in group), key=lambda p: p.score)


def _diverse(sequence):
    """Keep the usual first walk, then try distinct frames in the ranked tail."""
    indexed = enumerate(sequence)
    first = next(indexed, None)
    if first is None:
        return
    yield first
    # The first eight plans come from an initial group of openings. The
    # subsequent group is ranked across the remaining base faces.
    seen = {first[1].fi}
    repeated = []
    for index, plan in sorted(indexed, key=lambda pair: (pair[0] < 8, pair[0])):
        if plan.fi in seen:
            repeated.append((index, plan))
        else:
            seen.add(plan.fi)
            yield index, plan
    yield from repeated


def _bounded(sequence, attempts):
    """Reserve at most six million native visits, including all restarts.

    Only a truncated plan can benefit from more visits. A fully traversed
    but unresolved plan is skipped when increasing the allowance.
    """
    pending = _diverse(sequence)
    for budget, allowance in ((1_500_000, 80_000), (2_000_000, 500_000), (2_500_000, 1_250_000)):
        retry = []
        for index, plan in pending:
            limit = 200_000 if not attempts else allowance
            if budget < limit:
                break
            # The caller may append metric exclusions to plan.program.
            # Keep the original untouched for retries from the whole domain.
            yield index, copy(plan), limit
            stats = attempts[-1].get("coverage", {})
            budget -= stats.get("nodes", limit)
            if stats.get("work_limit"):
                retry.append((index, plan))
        pending = retry


def solve(faces, max_plans=None, *, universal=False):
    """Return Tor's status and proof with a record of all attempted plans.

    universal=True uses a fixed schedule of native visit limits. The
    default runs the original plan sequence without any visit limits.
    max_plans only limits test coverage. Failure to close a plan always
    leaves the case OPEN unless another plan proves the entire answer.
    """
    if max_plans is not None and (type(max_plans) is not int or max_plans < 0):
        raise ValueError("max_plans must be a nonnegative integer or None")
    attempts = []
    report = dict(
        status="OPEN",
        k=None,
        reason="no one-circle walk",
        realizations=[],
        certificate={},
        attempts=attempts,
        global_search_complete=False,
        proper_count=None,
    )
    if max_plans == 0:
        report["reason"] = "test plan limit is zero"
        return report
    oriented = solver.orient_faces([list(f) for f in faces])
    labels = sorted(set().union(*map(set, oriented)))
    numbering = {v: i for i, v in enumerate(labels)}
    oriented = [[numbering[i] for i in f] for f in oriented]
    report.update(
        schema="swift-one-interval-v1",
        input_labels=labels,
        unit_edge_length=1,
    )
    bands, equations = project.cover(oriented)
    bands += tangency.exclusions(oriented) + fold_square.exclusions(oriented)
    report.update(equations=equations, excluded_distances=bands)
    if universal:
        sequence = _bounded(plans(oriented), attempts)
    else:
        sequence = ((i, p, 0) for i, p in enumerate(plans(oriented)))
    if max_plans is not None:
        sequence = islice(sequence, max_plans)
    for index, plan, limit in sequence:
        report.update(k=plan.k, certificate={}, reason="unresolved terminal or singular anchors")
        attempt = dict(base=plan.fi, seeds=list(plan.seeds), closed=False)
        if universal:
            attempt.update(walk_index=index, node_limit=limit)
        attempts.append(attempt)
        start = monotonic()
        try:
            original = plan.program()
            if bands:
                suffix = str(len(bands)) + "\n" + "".join("%d %d %.17g %.17g\n" % b for b in bands)
                plan.program = lambda: original + suffix
            with native.visit_limit(limit):
                closed, items, proof = solver.Certificate(plan, inf).run()
            proof["kernel_sha256"] = proof["program_sha256"]
            proof["program_sha256"] = sha256(original.encode("ascii")).hexdigest()
            report["certificate"] = proof
            attempt.update(
                closed=closed, coverage=proof["coverage"], checks=proof["terminal_checks"]
            )
            if proof["coverage"].get("work_limit"):
                report.update(reason="walk visit limit", certificate={})
                continue
            if closed:
                stats = proof["coverage"]
                if stats["unresolved"] or 2 * stats["closed_cells"] != stats["cells"] + 2:
                    raise ArithmeticError("Incomplete angular subdivision")
                for i, item in enumerate(items, 1):
                    item["id"] = i
                report.update(
                    status="COMPLETE" if items else "EMPTY",
                    global_search_complete=True,
                    proper_count=len(items),
                    realizations=items,
                    reason="all branches certified",
                )
                break
        except (ArithmeticError, solver.Unresolved) as error:
            attempt["error"] = report["reason"] = str(error)
        finally:
            attempt["elapsed_seconds"] = monotonic() - start
    return report
