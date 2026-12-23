"""Turn a Universal Swift reflection witness into exact unit-edge coordinates.

The only source inputs are the labelled triangle/square map and a realization
with binary64 enclosures. The numerical centre is never accepted on its own.
Rational contraction proves a unique tuple, including when recognition of
individual algebraic numbers is unsuccessful.
"""

import math
import re
from fractions import Fraction
from itertools import combinations

import sympy as sp

from atlas_api import evaluate, recognize_parameters

# Swift v1 emits the frame in prose. Only recognize the producer's two formats.
_TWO_PLANES = (
    "Unit edges, square diagonals squared two, "
    "y[first vertex]=0 and the two listed reflections in x=0 and z=0"
)
_ONE_PLANE = re.compile(
    r"Unit edges, square diagonals squared two\. The listed reflection in x=0 "
    r"fixes vertex (\d+) and swaps vertices (\d+) and (\d+)\. "
    r"Vertex \1 is the origin\. x\[\2\]=1/2, y\[\2\]>0 and z\[\2\]=0\."
)


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _bounds(body):
    raw = body["coordinate_boxes"]
    _check(len(raw) >= 4, "Too few vertices for a Swift box")
    result = []
    for row in raw:
        _check(len(row) == 3, "Expected an interval triple for each vertex")
        for a, b in row:
            _check(
                all(type(x) in (int, float) and math.isfinite(x) for x in (a, b)) and a < b,
                "Expected finite increasing coordinate bounds",
            )
            # Preserve even subnormal endpoints, including nextafter(0, ±inf).
            result.append((sp.Rational(a), sp.Rational(b)))
    return result


def _chords(faces, n):
    edges, diagonals = set(), set()
    for face in faces:
        _check(len(face) in (3, 4), "Swift enclosure recovery requires triangles or squares")
        _check(
            all(type(v) is int and 0 <= v < n for v in face) and len(set(face)) == len(face),
            "Invalid dense face",
        )
        for i, j in combinations(range(len(face)), 2):
            target = diagonals if len(face) == 4 and j - i == 2 else edges
            target.add(tuple(sorted((face[i], face[j]))))
    _check({v for edge in edges for v in edge} == set(range(n)), "Missing face labels")
    _check(edges.isdisjoint(diagonals), "A square diagonal is also an edge")
    return {pair: 1 if pair in edges else 2 for pair in sorted(edges | diagonals)}


def _linear(faces, body, boxes, chords, x):
    n = len(boxes) // 3
    mirrors = body["reflections"]
    _check(len(mirrors) in (1, 2), "Expected one or two reflection permutations")
    equations = []
    for k, p in zip((0, 2), mirrors):
        _check(
            all(type(j) is int for j in p) and sorted(p) == list(range(n)),
            "Invalid reflection permutation",
        )
        for i, j in enumerate(p):
            _check(p[j] == i, "Reflection must be an involution")
            if i > j:
                continue
            for t in range(3):
                equations.append(x[3 * i + t] - (-1 if t == k else 1) * x[3 * j + t])
            if i < j and chords.get((i, j)) == 1:
                # A unit edge exchanged by a reflection has endpoints at ±1/2.
                lo, hi = boxes[3 * i + k]
                _check(lo > 0 or hi < 0, "Mirror edge sign is undetermined")
                equations.append(2 * x[3 * i + k] - (1 if lo > 0 else -1))

    description = body["defining_equations"]
    if len(mirrors) == 2:
        _check(description == _TWO_PLANES, "Unrecognized two-plane Swift frame")
        equations.append(x[1])
    else:
        match = _ONE_PLANE.fullmatch(description)
        _check(match, "Unrecognized one-plane Swift frame")
        v, a, b = map(int, match.groups())
        _check(
            max(v, a, b) < n
            and len({v, a, b}) == 3
            and mirrors[0][v] == v
            and mirrors[0][a] == b
            and chords.get(tuple(sorted((a, b)))) == 1,
            "Invalid Swift reflection anchors",
        )
        _check(boxes[3 * a + 1][0] > 0 and boxes[3 * a][0] > 0, "Wrong anchor signs")
        equations.extend((x[3 * v + 1], x[3 * v + 2], x[3 * a + 2]))

    for f in faces:
        if len(f) == 4:
            # Opposite corners have the same midpoint.
            for k in range(3):
                equations.append(sum((-1) ** j * x[3 * v + k] for j, v in enumerate(f)))
    return equations


def _distance2(a, b):
    return sum((x - y) * (x - y) for x, y in zip(a, b))


def _reduce(faces, body, boxes, chords):
    x = sp.symbols(f"x0:{len(boxes)}")
    linear = _linear(faces, body, boxes, chords, x)
    solutions = sp.linsolve(linear, x)
    _check(len(solutions) == 1, "Inconsistent reflection and face constraints")
    (affine,) = solutions
    free = [i for i, v in enumerate(x) if v == affine[i]]
    _check(0 < len(free), "Unexpected number of free coordinates")
    parameters = sp.symbols(f"t0:{len(free)}")
    names = dict(zip((x[i] for i in free), parameters))
    affine = [v.xreplace(names) for v in affine]
    coords = [affine[i : i + 3] for i in range(0, len(boxes), 3)]
    equations = [
        sp.Poly(_distance2(coords[i], coords[j]) - length, *parameters, domain=sp.QQ)
        for (i, j), length in chords.items()
    ]
    # Span all chord polynomials over Q, including their constant terms.
    # Thus every equation omitted from the square subsystem follows exactly.
    terms = sorted(set().union(*(p.monoms() for p in equations)))
    matrix = sp.Matrix([[p.coeff_monomial(m) for m in terms] for p in equations])
    pivots = matrix.T.rref()[1]
    _check(len(pivots) == len(free), "Reduced chord equations do not form a square system")
    return free, parameters, coords, sp.Matrix([equations[i].as_expr() for i in pivots])


def _isolate(free, parameters, coords, equations, boxes):
    """Certify rational cubes for the same root, one readable and one tight."""
    jacobian = equations.jacobian(parameters)
    hessian = max(sum(abs(x) for x in sp.hessian(f, parameters)) for f in equations)

    def step(c):
        subs = dict(zip(parameters, c))
        inv = jacobian.xreplace(subs).inv()
        # G(x) = x - J(c)^(-1) F(x). On a cube of radius r about c,
        # ||DG||_inf <= ||J(c)^(-1)||_inf * hessian * r (F is quadratic).
        return inv * equations.xreplace(subs), inv.norm(sp.oo) * hessian

    def rounded(c, scale):
        return c.applyfunc(lambda x: sp.floor(x * scale + sp.S.Half) / scale)

    inner = sp.Matrix([sum(boxes[i]) / 2 for i in free])
    for _ in range(4):
        delta, _ = step(inner)
        inner = rounded(inner - delta, 2**256)
    tiny = sp.Rational(1, 2**210)
    delta, slope = step(inner)
    _check(max(map(abs, delta)) + slope * tiny * tiny < tiny, "Inner contraction failed")

    subs = dict(zip(parameters, inner))
    for (lo, hi), expr in zip(boxes, (v for row in coords for v in row)):
        value = expr.xreplace(subs)
        width = tiny * sum(abs(expr.diff(t)) for t in parameters)
        _check(
            lo < value - width <= value + width < hi,
            "The isolated root does not fit the Swift coordinate bounds",
        )

    # Prefer a short rational specification. A larger radius is harmless
    # only after a fresh contraction proof with the rounded centre.
    for digits in (6, 9, 12, 15):
        radius = sp.Rational(1, 10**digits)
        center = rounded(inner, 10**digits)
        if not all(
            center[k] - radius < boxes[i][0] <= boxes[i][1] < center[k] + radius
            for k, i in enumerate(free)
        ):
            continue
        try:
            delta, slope = step(center)
        except sp.matrices.exceptions.NonInvertibleMatrixError:
            continue
        norm, shift = slope * radius, max(map(abs, delta))
        if shift + norm * radius < radius:
            # The outer cube contains every free interval. The inner cube
            # maps into all supplied bounds. Hence they isolate the same zero.
            return {
                "parameters": list(map(str, parameters)),
                "coordinates": [list(map(str, row)) for row in coords],
                "equations": list(map(str, equations)),
                "center": list(map(str, center)),
                "radius": str(radius),
                "norm": str(norm),
                "displacement": str(shift),
                "inner_center": list(map(str, inner)),
                "inner_radius": str(tiny),
            }
    raise ArithmeticError("No verified outer isolation cube contains the Swift bounds")


def recover(faces, body):
    """Return (exact triples or None, isolated model) in Swift's labelled frame.

    The optional explicit expansion is accepted only after exact substitution
    and comparison against the input intervals. Only polynomials constructed
    here from integer labels enter the historical parameter recognizer.
    """
    boxes = _bounds(body)
    chords = _chords(faces, len(boxes) // 3)
    free, parameters, coords, equations = _reduce(faces, body, boxes, chords)
    model = _isolate(free, parameters, coords, equations, boxes)
    # Start numerical recognition at the high-precision centre. The shared
    # recognizer checks every equation and membership of the whole tuple.
    values = recognize_parameters(
        dict(model, center=model["inner_center"], radius=model["inner_radius"])
    )
    if values is None:
        return None, model
    rows = [tuple(evaluate(v, values, exact=True) for v in row) for row in coords]
    for (lo, hi), v in zip(boxes, (v for row in rows for v in row)):
        _check(
            (v - Fraction(lo)).sign() >= 0 and (v - Fraction(hi)).sign() <= 0,
            "Explicit coordinate outside the Swift bounds",
        )
    for (i, j), length in chords.items():
        _check(_distance2(rows[i], rows[j]) == length, "Explicit face chord differs")
    return rows, model


def implicit_table(model):
    """Build an Atlas-compatible exact table for the jointly isolated tuple."""
    names = model["parameters"]
    rows = model["coordinates"]
    norm, shift, radius = map(Fraction, (model["norm"], model["displacement"], model["radius"]))
    _check(
        0 <= norm < 1
        and 0 <= shift
        and shift + norm * radius < radius
        and len(names) == len(model["center"]) == len(model["equations"]),
        "Invalid contraction data",
    )
    return {
        "frame": {"name": "Swift reflection frame, unit edges"},
        "constants": [
            {
                "kind": "isolated_real_system",
                "names": names,
                "equations": model["equations"],
                "center": model["center"],
                "radius": model["radius"],
                "definition": "Unique common real zero in the indicated closed rational box (sup norm).",
            }
        ],
        "vertices": [{"label": i, "coordinates": list(row)} for i, row in enumerate(rows)],
        "vertex_count": len(rows),
        "unit_edge": True,
        "exact": True,
        "quality": "exact-implicit",
        "positive_magnitudes": None,
    }
