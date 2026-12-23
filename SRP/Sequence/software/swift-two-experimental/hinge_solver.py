"""Swift Two's lifted two-seed interval engine and deterministic replay."""

from collections import Counter
from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
from hashlib import sha256
import json
from math import isfinite
import os
from pathlib import Path
import platform
import shutil
import subprocess
from tempfile import TemporaryDirectory

import walk_two
import hinge_plan
from hinge_positive import Positive

HERE = Path(__file__).resolve().parent
SCHEMA = "swift-two-signed-interval-v2"
REFINED = "swift-two-signed-interval-v3"
SOURCES = (
    "hinge.cpp",
    "hinge_arithmetic.hpp",
    "hinge_geometry.hpp",
    "hinge_linear.hpp",
    "hinge_methods.inc",
)
FLAGS = ("-O3", "-std=c++17", "-Wall", "-Wextra", "-fno-fast-math", "-ffp-contract=off")


@lru_cache(None)
def build():
    cc = shutil.which(os.environ.get("CXX", "c++"))
    if not cc:
        raise RuntimeError("Swift Two needs a C++17 compiler")
    key = sha256(repr((cc, platform.machine(), platform.system(), FLAGS)).encode())
    key.update(subprocess.check_output([cc, "--version"]))
    for name in SOURCES:
        key.update(sha256((HERE / name).read_bytes()).digest())
    root = Path(os.getenv("TOR_KERNEL_CACHE", Path.home() / ".cache/srp-tor"))
    root.mkdir(parents=True, mode=0o700, exist_ok=True)
    if root.stat().st_uid != os.getuid() or root.stat().st_mode & 0o022:
        raise PermissionError("Use a private TOR_KERNEL_CACHE directory")
    target = root / ("swift-two-folds-" + key.hexdigest())
    if not target.is_file():
        with TemporaryDirectory(dir=root) as folder:
            tmp = Path(folder) / "interval"
            subprocess.run([cc, *FLAGS, HERE / "hinge.cpp", "-o", tmp], check=True)
            tmp.replace(target)
    return target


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
        and (not limit or stats["nodes"] + stats["bisections"] <= limit)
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
    child.stdin.write(program.rstrip().encode() + b"\n")
    child.stdin.flush()
    parts = []
    for line in child.stdout:
        parts.append(line)
        if line.startswith(b"summary "):
            return b"".join(parts)
    raise ArithmeticError("Truncated native stream")


def cover(program, edges, reference, refined=False, three=False, one=False):
    args = [build()]
    if one:
        args.append("--one")
    if three:
        args.append("--three")
    if refined:
        args.append("--refined")
    if reference:
        args.append("--replay")
    data = _execute(args, program)
    tables, boxes, stats = {}, [], None
    for line in data.decode().splitlines():
        kind, *fields = line.split()
        if stats is not None:
            raise ArithmeticError("Unexpected data after cover")
        if kind == "table":
            tables[fields[0]] = int(fields[1])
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
        else:
            raise ArithmeticError("Invalid cover output")
    if stats is None or not tables:
        raise ArithmeticError("Truncated cover")
    return tables, boxes, stats, sha256(data).hexdigest()


def solve(faces, *, nodes=3000000, trace=None, reference=False, refined=False):
    if type(nodes) is not int or not 0 <= nodes < 2**64:
        raise ValueError("Invalid node bound")
    labels, oriented = walk_two.normalize(faces)
    result = dict(
        schema=REFINED if refined else SCHEMA,
        status="OPEN",
        k=2,
        unit_edge_length=1,
        global_search_complete=False,
        proper_count=None,
        realizations=[],
        input_labels=labels,
        reason="no independent pair found",
        certificate={},
    )
    program, edges, plan = hinge_plan.prepare(oriented, nodes)
    if not program:
        return result
    if trace:
        trace(plan)
    return finish(result, oriented, program, edges, plan, nodes, reference, refined, trace)


def finish(result, oriented, program, edges, plan, nodes, reference, refined, trace):
    tables, boxes, stats, digest = cover(program, edges, reference, refined, result["k"] == 3, result["k"] == 1)
    receipt = dict(
        plan=plan,
        node_limit=nodes,
        tables=tables,
        coverage=stats,
        program_sha256=sha256(program.encode()).hexdigest(),
        cover_sha256=digest,
    )
    if trace:
        trace(stats)
    if not verify_tree(stats, len(boxes), nodes):
        result.update(
            reason="depth limit" if stats["unresolved"] else "incomplete cover", partial=receipt
        )
        return result
    outcomes = []
    items = []
    if boxes:
        model = Positive(oriented, joint=True, refined=refined)
        if refined:
            # Narrow boxes give tighter witnesses for later uniqueness tests.
            boxes.sort(key=lambda box: max(max(b - a, d - c) for a, b, c, d in box.values()))
        for box in boxes:
            status = model.classify(box)
            outcomes.append(status)
            if status not in ("ROOT", "IMPROPER", "EMPTY"):
                if refined:
                    receipt.update(terminal_checks=dict(Counter(outcomes)), terminal_order=outcomes)
                result.update(reason="unresolved geometric terminal", partial=receipt)
                return result
        items = model.realizations()
    if bool(items) != ("ROOT" in outcomes):
        raise ArithmeticError("Realization witness mismatch")
    receipt.update(terminal_checks=dict(Counter(outcomes)), terminal_order=outcomes)
    result.update(
        certificate=receipt,
        reason="all branches certified",
        status="COMPLETE" if items else "EMPTY",
        global_search_complete=True,
        proper_count=len(items),
        realizations=items,
    )
    return result


def replay(faces, saved):
    if (
        saved.get("schema") not in (SCHEMA, REFINED)
        or saved.get("status") not in ("EMPTY", "COMPLETE")
        or not saved.get("global_search_complete")
    ):
        raise ValueError("Expected a signed interval decision")
    fresh = solve(
        faces,
        nodes=saved["certificate"]["node_limit"],
        reference=True,
        refined=saved["schema"] == REFINED,
    )
    for field, value in json.loads(json.dumps(fresh)).items():
        if saved.get(field) != value:
            raise ValueError(f"Signed interval replay differs in {field}")
    return fresh
