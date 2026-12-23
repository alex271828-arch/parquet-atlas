"""Exact presentations from a checked Universal Swift realization.

The source frame and each alternative are related by a proper isometry.
Floating-point computations only nominate frames or short identities.
"""

from functools import lru_cache

import numpy as np
import sympy as sp

from atlas_api import (
    A,
    Frame,
    _score,
    apply_frame,
    apply_frame_numeric,
    constant_values,
    evaluate,
    parse_exact,
    present,
    rank_frames,
    symbols_for,
)
from boxes import implicit_table, recover
from rings import present_ring


def _frames(rows, faces):
    points = np.array([[float(t) for t in p] for p in rows])
    proposals = rank_frames(points, faces, limit=3)
    # Include the source pose even when it missed the numerical shortlist.
    original = Frame("original frame")
    if original not in proposals:
        proposals.append(original)
    edges = sorted({tuple(sorted((a, b))) for f in faces for a, b in zip(f, f[1:] + f[:1])})
    source_degree = max(t.degree() for p in rows for t in p)
    best = None
    for frame in proposals:
        if best is not None:
            # Do not spend the bulk of the search simplifying large collections
            # of extra constants if a short radical table is already available.
            count = _score(apply_frame_numeric(frame, points))[0]
            if not best[2] and count > max(10, 2 * len(best[1]["constants"]) + 2):
                continue
        try:
            xyz = apply_frame(frame, rows)
        except ValueError:
            continue  # a projected axis vanished in exact arithmetic
        degree = max(t.degree() for row in xyz for t in row)
        if degree > max(16, source_degree):
            continue  # avoid gratuitous field extensions in alternative frames
        result = present(xyz, edges=edges)
        roots = [c for c in result["constants"] if c.get("kind") == "root"]
        # Prefer a shared generator to several separate isolations, other things equal.
        score = (result["score"] + 24 * max(0, len(roots) - 1), degree, len(result["constants"]))
        if best is None or score < best[0]:
            best = (score, result, roots, frame)
    if best is None:
        raise ArithmeticError("No exact frame was available")
    _, result, _, frame = best
    return {
        "quality": "exact",
        "frame": frame.to_dict(),
        "constants": result["constants"],
        "vertices": [
            {"label": i, "coordinates": list(v)} for i, v in enumerate(result["coordinates"])
        ],
    }


def verify_explicit(table, rows):
    """Re-evaluate every emitted formula from its serialized definitions.

    These are generated expressions, never source text from the Swift record.
    In particular the original FLINT root index is used to resolve conjugates.
    """
    expected = apply_frame(Frame.from_dict(table["frame"]), rows)
    symbols = symbols_for(table)
    constants = constant_values(table, symbols, exact=True)
    for c in table["constants"]:
        if c.get("kind") == "root":
            value = constants[c["name"]]
            if value.degree() <= 2:
                raise ArithmeticError("A rational or quadratic was left as an indexed root")
            if "isolating_interval" in c:
                lo, hi = (A(v) for v in c["isolating_interval"])
                if (value - lo).sign() <= 0 or (hi - value).sign() <= 0:
                    raise ArithmeticError("Wrong root interval")

    @lru_cache(None)
    def scalar(text):
        if text in constants:
            return constants[text]
        if text.startswith("-") and text[1:] in constants:
            return -constants[text[1:]]
        return evaluate(sp.sympify(text, locals=symbols), constants, exact=True)

    if len(table["vertices"]) != len(expected):
        raise ArithmeticError("Incomplete vertex table")
    for i, (item, point) in enumerate(zip(table["vertices"], expected)):
        triple = tuple(map(scalar, item["coordinates"]))
        if item["label"] != i or tuple(point) != triple:
            raise ArithmeticError(f"Coordinate identity failed at Swift vertex {i}")


def generate(faces, body):
    """Build a unit-edge Atlas-style table in the original Swift label order."""
    if "coordinates" in body:
        rows = [tuple(map(parse_exact, p)) for p in body["coordinates"]]
        source = "swift"
    else:
        rows, model = recover(faces, body)
        if rows is None:
            table = implicit_table(model)
            table["source"] = "isolated"
            table["certificate"] = {
                key: model[key] for key in ("norm", "displacement", "inner_center", "inner_radius")
            }
            return table
        source = "recognized"

    # The decision certifies unit edges. Check the scale independently on
    # a reference edge to catch mistakes when importing the Cartesian data.
    i, j = faces[0][:2]
    diffs = [a - b for a, b in zip(rows[i], rows[j])]
    squares = sorted([x * x for x in diffs], key=lambda x: x.degree())
    if squares[0] + squares[1] != 1 - squares[2]:
        raise ArithmeticError("Nonunit reference edge")
    table = present_ring(faces, rows)
    if table is None:
        table = _frames(rows, faces)
    table.update(exact=True, unit_edge=True, vertex_count=len(rows), source=source)
    verify_explicit(table, rows)
    return table
