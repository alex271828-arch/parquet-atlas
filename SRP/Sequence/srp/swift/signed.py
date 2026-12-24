"""Exhaust the signed half-fold domain and certify the surviving boxes.

The proof has three steps, identical for all seed counts. First choose the
seed edges and propagation order. Cover the domain by a tree of finite bin
choices followed by interval bisections. Finally, either exclude each leaf
or account for it by a geometrically certified witness. The branch can
report EMPTY or COMPLETE only after both coverage checks succeed.
"""

import subprocess
from collections import Counter
from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
from hashlib import sha256
from math import isfinite
from pathlib import Path

from srp.native import build as build_kernel

from .signed_plan import prepare

NODE_LIMIT = 3_000_000


def solve(surface, k, seed=None, *, reference=False):
    """Exhaust the signed cover of an oriented surface in dense vertex labels.

    The prescribed seed is used only at k=1. The two-seed plan searches for
    independent closures. The three-seed plan starts from a triangular face.
    """
    if k not in (1, 2, 3) or (k == 1) != (seed is not None):
        raise ValueError("Expected a single marked edge precisely when k=1")
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    result = dict(
        status="OPEN",
        global_search_complete=False,
        proper_count=None,
        realizations=[],
        certificate={},
    )
    prepared = prepare(surface, k, seed, NODE_LIMIT)
    if prepared is None:
        return dict(result, reason="no independent pair found")
    program, edges, plan = prepared
    tables, boxes, stats, digest = cover(program, edges, k, reference)
    receipt = dict(
        plan=plan,
        node_limit=NODE_LIMIT,
        tables=tables,
        coverage=stats,
        program_sha256=sha256(program.encode()).hexdigest(),
        cover_sha256=digest,
    )
    if not verify_tree(stats, len(boxes), NODE_LIMIT):
        reason = "depth limit" if stats["unresolved"] else "incomplete cover"
        return dict(result, reason=reason, partial=receipt)

    outcomes = []
    items = []
    if boxes:
        from .terminals import Positive

        # Narrower boxes give tighter witnesses for later uniqueness tests.
        boxes.sort(key=lambda box: max(max(b - a, d - c) for a, b, c, d in box.values()))
        model = Positive(surface)
        for box in boxes:
            status = model.classify(box)
            outcomes.append(status)
            if status not in ("ROOT", "IMPROPER", "EMPTY"):
                receipt.update(terminal_checks=dict(Counter(outcomes)), terminal_order=outcomes)
                return dict(result, reason="unresolved geometric terminal", partial=receipt)
        items = model.representatives()
    if bool(items) != ("ROOT" in outcomes):
        raise ArithmeticError("Realization witness mismatch")
    receipt.update(terminal_checks=dict(Counter(outcomes)), terminal_order=outcomes)
    return dict(
        result,
        certificate=receipt,
        reason="all branches certified",
        status="COMPLETE" if items else "EMPTY",
        global_search_complete=True,
        proper_count=len(items),
        realizations=items,
    )


def verify_tree(stats, n, limit):
    """Check the arities of the finite-domain search and the final binary trees."""
    return (
        stats["covered"] == 1
        and stats["unresolved"] == 0
        and stats["nodes"] >= 1
        and stats["children"] + 1 == stats["nodes"]
        and 2 * stats["branches"] <= stats["children"]
        and stats["lifted"] + 2 * stats["bisections"] == stats["refinements"]
        and stats["terminals"] == n <= stats["lifted"] + stats["bisections"]
        and (stats["nodes"] + stats["bisections"] <= limit)
    )


def cover(program, edges, k, reference):
    """Read the native transcript. Each fold gives two closed intervals."""
    args = [build(), str(k)]
    if reference:
        args.append("--replay")
    data = _execute(args, program)
    tables, boxes, stats = {}, [], None
    for line in data.decode().splitlines():
        kind, *fields = line.split()
        if stats is not None:
            raise ArithmeticError("Unexpected data after cover")
        if kind == "table":
            key, count = fields
            if key in tables:
                raise ArithmeticError("Duplicate vertex table")
            tables[key] = int(count)
        elif kind == "terminal":
            coords = list(map(float, fields))
            if (
                len(coords) != 4 * len(edges)
                or not all(map(isfinite, coords))
                or any(x > y for x, y in zip(coords[::2], coords[1::2]))
            ):
                raise ArithmeticError("Invalid terminal fold box")
            boxes.append({e: tuple(coords[4 * j : 4 * j + 4]) for j, e in enumerate(edges)})
        elif kind == "summary":
            stats = {k: int(v) for k, v in (s.split("=") for s in fields)}
            if len(stats) != len(fields) or any(v < 0 for v in stats.values()):
                raise ArithmeticError("Invalid cover counters")
        else:
            raise ArithmeticError("Invalid cover output")
    if stats is None or not tables:
        raise ArithmeticError("Truncated cover")
    return tables, boxes, stats, sha256(data).hexdigest()


@lru_cache(None)
def build():
    source = Path(__file__).with_name("hinge.cpp")
    return build_kernel(
        source,
        "linear.hpp",
        "links.hpp",
        "signed_interval.hpp",
        "interval.hpp",
        flags=("-Wall", "-Wextra"),
    )


_streams = ContextVar("swift_native_streams", default=None)


@contextmanager
def share_tables():
    """Reuse vertex tables for a serial sequence of maps in this interpreter."""
    pool = {}
    token = _streams.set(pool)
    try:
        yield
    finally:
        _streams.reset(token)
        for child in pool.values():
            child.stdin.close()
            child.stdout.close()
            child.wait()


def _execute(args, program):
    pool = _streams.get()
    if pool is None:
        return subprocess.check_output(args, input=program.encode())
    key = tuple(args)
    if key not in pool:
        pool[key] = subprocess.Popen(
            [*args, "--stream"], stdin=subprocess.PIPE, stdout=subprocess.PIPE
        )
    child = pool[key]
    child.stdin.write(program.encode())
    child.stdin.flush()
    parts = []
    for line in child.stdout:
        parts.append(line)
        if line.startswith(b"summary "):
            return b"".join(parts)
    raise ArithmeticError("Truncated native stream")
