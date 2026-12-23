#!/usr/bin/env python3
"""Compute the Atlas volumes from Sequence labelled coordinates and face cycles."""

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import monotonic

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "swift-coordinates"))

import sympy as sp
from atlas_api import constant_values, evaluate, symbols_for
from atlas_math import _decimal, _expression, _math, _op, _row, _symbol
from flint import ctx
from volume_arithmetic import rounded_decimal
from volumes import boundary_expression, volume_for

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "output/swift-coordinates/all-002/coordinates.json"
TARGET = ROOT / "tmp/atlas-1.62/volumes.json"


def volume_mathml(expression, number):
    equation = _row(_symbol("V"), _op("="), _expression(expression))
    decimal = _row(_op("≈"), _decimal(number))
    return _math(equation + decimal, displayed=True)


def ring_volume(faces, body, symbols):
    """Use the new ring dictionary's apothem c1 and signed pyramid scales a, b."""
    n = max(map(len, faces))
    if n not in (7, 9, 11) or not {"q", "R", "c1"} <= symbols.keys():
        return None
    bases = [f for f in faces if len(f) == n]
    if len(bases) != 2 or set(bases[0]).intersection(bases[1]):
        return None
    base_ids = set(bases[0] + bases[1])
    if "h" in symbols:
        if len(body["vertices"]) != 2 * n:
            raise ValueError("Unexpected extra vertices on an antiprism")
        return n * symbols["h"] * (symbols["R"] + 2 * symbols["c1"]) / 6
    # The two ends have area n*c1/2 each. The remaining vertices are the
    # tips of unit square pyramids, of volume sqrt(2)/6 each. A tip scales
    # the ring by q + s*sqrt(2) (a, outside) or q - s*sqrt(2) (b, inside).
    delta = 0
    for p in body["vertices"]:
        if p["label"] in base_ids:
            continue
        names = {
            str(name)
            for x in p["coordinates"][:2]
            for name in sp.sympify(x, locals=symbols).free_symbols
        } & {"a", "b"}
        if len(names) != 1:
            raise ValueError("Missing signed tip scale")
        delta += 1 if "a" in names else -1
    return n * symbols["c1"] / 2 + delta * sp.sqrt(2) / 6


def calculate(faces, body):
    """Use the oriented boundary even for nonconvex solids and certify the displayed rounding."""
    name = body["identifier"]
    shape = {"faces": faces}
    symbols = symbols_for(body)
    expr = boundary_expression(shape, body, symbols)
    with ctx.workprec(384):
        values = constant_values(body, symbols)
        ball = evaluate(expr, values)
        if ball < 0:
            expr, ball = -expr, -ball
        decimal = rounded_decimal(ball)
        short = ring_volume(faces, body, symbols)
        if short is None:
            result = volume_for(
                shape,
                {"identifier": name, "exact_coordinate_display": body},
                raw={"expression": str(expr), "approximate": decimal},
            )
        else:
            exact = constant_values(body, symbols, exact=True)
            if evaluate(short, exact, True) != evaluate(expr, exact, True):
                raise ArithmeticError(f"{name}: ring formula differs from boundary determinant")
            result = {"expression": str(short), "approximate": decimal}
        printed = sp.sympify(result["expression"], locals=symbols)
        if not printed.free_symbols <= set(symbols.values()):
            raise ValueError(f"{name}: undeclared volume constant")
        if rounded_decimal(evaluate(printed, values)) != decimal:
            raise ArithmeticError(f"{name}: expression and boundary round differently")
    result["mathml"] = volume_mathml(result["expression"], decimal)
    return result


def tasks(data):
    """Validate input identities and labels before the geometric operations."""
    seen = set()
    for m in data:
        if (
            m["status"] != "COMPLETE"
            or m["unit_edge_length"] != 1
            or m["proper_count"] != len(m["realizations"])
        ):
            raise ValueError("Expected complete unit-edge coordinate export")
        for body in m["realizations"]:
            name = body["identifier"]
            labels = [v["label"] for v in body["vertices"]]
            if (
                not body["unit_edge"]
                or not body["exact"]
                or name in seen
                or m["candidate_id"] != body["candidate_id"]
                or labels != list(range(len(m["input_labels"])))
            ):
                raise ValueError(f"Invalid realization {name}")
            seen.add(name)
            yield m["faces"], body


def build(source=SOURCE, target=TARGET, workers=5):
    start = monotonic()
    work = list(tasks(json.loads(Path(source).read_bytes())))
    if not work or workers < 1:
        raise ValueError("Empty input or invalid workers")

    # Put the longer high-degree computations at the front of the queue.
    def score(job):
        _, b = job
        return (
            b["quality"] == "exact-implicit",
            max((len(c.get("coefficients", ())) for c in b["constants"]), default=0),
            len(b["vertices"]),
        )

    results = {}
    errors = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending = {
            pool.submit(calculate, faces, b): b["identifier"]
            for faces, b in sorted(work, key=score, reverse=True)
        }
        for i, future in enumerate(as_completed(pending), 1):
            name = pending[future]
            try:
                results[name] = future.result()
            except Exception as error:
                print(name, repr(error), flush=True)
                errors.append((name, error))
            if i % 100 == 0 or i == len(work):
                print(
                    f"{len(results)}/{len(work)} volumes, {monotonic() - start:.2f} s", flush=True
                )
    if errors:
        raise ArithmeticError(f"{len(errors)} volumes failed, first {errors[0][0]}") from errors[0][
            1
        ]
    ordered = {b["identifier"]: results[b["identifier"]] for _, b in work}
    target = Path(target)
    target.parent.mkdir(exist_ok=True, parents=True)
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=target.parent, delete=False) as f:
        json.dump(ordered, f, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
        f.write("\n")
    os.replace(f.name, target)
    return ordered


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    inputs = p.add_mutually_exclusive_group()
    inputs.add_argument("--source", type=Path, default=SOURCE)
    inputs.add_argument("--atlas-id", help="print one volume from the embedded coordinate table")
    p.add_argument("--out", type=Path, default=TARGET)
    p.add_argument("--workers", type=int, default=min(5, os.cpu_count() or 1))
    args = p.parse_args()
    if args.atlas_id:
        from check_atlas import read_atlas

        shapes, _ = read_atlas()
        matches = [(shape["faces"], r["exact_coordinate_display"])
                   for shape in shapes for r in shape["realizations"]
                   if r["identifier"] == args.atlas_id]
        if len(matches) != 1:
            p.error("Choose a realization in the finite catalogue or a stored family member.")
        faces, display = matches[0]
        result = calculate(faces, dict(display, identifier=args.atlas_id))
        print(f"{args.atlas_id}  V = {result['expression']} ≈ {result['approximate']}")
    else:
        build(args.source, args.out, args.workers)
