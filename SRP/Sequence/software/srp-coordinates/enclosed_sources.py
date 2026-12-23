"""Recover Forge's exact witnesses when the Atlas stores only coordinate boxes.

The square packets retain proof inputs from the very terminals used by the
Atlas. A checksum binds each packet to its ordered faces and original root
box. Each packet gives the source path and SHA-256, proper orbit/root number,
and the sign of the identity-label action that produced that root. Its
coordinate model is the matching models[orbit - 1].existence record from the
production terminal file. The SDE197 and triangle terminals are local to the
project. The other square packets contain the selected model fields from the
archived production run. The source frame is converted to the Atlas anchor
to verify exact coordinates, while the return value retains the same handedness
in the producer's often simpler frame.
"""

import ast
import ctypes
import json
import re
import sys
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import lcm
from pathlib import Path

import sympy as sp
from exact_runtime import A, parse_exact
from one_parameter.roots_exact import real_roots

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]


class EnclosureOnly(ValueError):
    def __init__(self, reason, presentation=None):
        super().__init__(reason)
        self.presentation = presentation


def _digest(obj):
    return sha256(json.dumps(obj, separators=(",", ":")).encode()).hexdigest()


def _read(path):
    return json.loads(path.read_bytes())


@lru_cache(maxsize=1)
def _square_packets():
    return _read(HERE / "forge_square_witnesses.json")


@lru_cache(maxsize=4)
def _saved_models(relative, digest):
    raw = (PROJECT / relative).read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Forge square terminal SHA-256 mismatch")
    return json.loads(raw)["models"]


def _minus(p, q):
    return [a - b for a, b in zip(p, q)]


def _dot(p, q):
    return sum((x * y for x, y in zip(p, q)), A(0))


def _cross(u, v):
    return [
        u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]
        for i in range(3)
    ]


def _basis_points(points, anchor, sign):
    a, b, c = anchor
    e1 = _minus(points[b], points[a])
    perp = _cross(e1, _minus(points[c], points[a]))
    n = _dot(perp, perp).sqrt()
    e1norm = _dot(e1, e1).sqrt()
    e1 = [x / e1norm for x in e1]
    e3 = [x / n for x in perp]
    e2 = _cross(e3, e1)
    return [
        [_dot(_minus(p, points[a]), axis) for axis in [e1, e2, [sign * x for x in e3]]]
        for p in points
    ]


def _inside(points, boxes, scale=1):
    return len(points) == len(boxes) and all(
        len(p) == len(box) == 3
        and all(
            (x - Q(lo) / scale).sign() >= 0 and (Q(hi) / scale - x).sign() >= 0
            for x, (lo, hi) in zip(p, box)
        )
        for p, box in zip(points, boxes)
    )


@lru_cache(maxsize=1)
def _snub_points():
    file = PROJECT / "research/forge_v152/verified/PDE9700/convex.json"
    geom = _read(file)["geometry"]
    if geom["vertex_order"] != list(range(60)):
        raise ValueError("Unexpected snub dodecahedron vertex order")
    return [[parse_exact(x) for x in row] for row in geom["coordinates_exact"]]


@lru_cache(maxsize=2)
def _snub_in_frame(anchor):
    return _basis_points(_snub_points(), anchor, 1)


def _recover_snub(shape, rec):
    rows = _snub_in_frame(tuple(shape["faces"][0][:3]))
    for sign in (1, -1):
        normalized = rows if sign == 1 else [[x, y, -z] for x, y, z in rows]
        if _inside(normalized, rec["coordinate_bounds"], rec["coordinate_scale"]):
            native = _snub_points()
            if sign == -1:
                native = [[x, y, -z] for x, y, z in native]
            return (
                native,
                "Forge symmetry frame, matched to every labelled Atlas dyadic bound and its handedness",
            )
    raise ValueError(
        "Neither exact snub dodecahedron pose lies in the Atlas coordinate bounds"
    )


@lru_cache(maxsize=10000)
def _parse_expression(s):
    return ast.parse(s, mode="eval").body


def _evaluate(s, values):
    def ev(n):
        if isinstance(n, ast.Constant) and type(n.value) is int:
            return A(n.value)
        if isinstance(n, ast.Name) and n.id in values:
            return values[n.id]
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            return -ev(n.operand)
        if isinstance(n, ast.BinOp):
            x, y = ev(n.left), ev(n.right)
            if isinstance(n.op, ast.Add):
                return x + y
            if isinstance(n.op, ast.Sub):
                return x - y
            if isinstance(n.op, ast.Mult):
                return x * y
            if isinstance(n.op, ast.Div):
                return x / y
            if (
                isinstance(n.op, ast.Pow)
                and isinstance(n.right, ast.Constant)
                and n.right.value == 2
            ):
                return x * x
        if (
            isinstance(n, ast.Call)
            and isinstance(n.func, ast.Name)
            and n.func.id == "sqrt"
            and len(n.args) == 1
        ):
            return ev(n.args[0]).sqrt()
        raise ValueError("Unsupported Forge coordinate expression")

    return ev(_parse_expression(s))


@lru_cache(maxsize=1)
def _polynomial_api():
    # FLINT computes the image of the entire rational polynomial in one number
    # field operation. Repeated qqbar Horner multiplication can grow enormous
    # intermediate minimal polynomials even for a degree-16 final coordinate.
    engine = sys.modules[A.__module__]
    ptr = engine.ptr
    slong = ctypes.c_long
    return (
        engine.bind("_fmpz_vec_init", [slong], ptr),
        engine.bind("_fmpz_vec_clear", [ptr, slong]),
        engine.bind("fmpz_set_str", [ptr, ctypes.c_char_p, ctypes.c_int], ctypes.c_int),
        engine.bind("_qqbar_evaluate_fmpq_poly", [ptr, ptr, ptr, slong, ptr]),
    )


def _horner(seq, x):
    cs = list(map(Q, seq))
    while cs and not cs[-1]:
        cs.pop()
    if len(cs) <= 1:
        return A(cs[0]) if cs else A(0)
    den = lcm(*(c.denominator for c in cs))
    allocate, clear, set_int, evaluate = _polynomial_api()
    n = len(cs)
    size = ctypes.sizeof(ctypes.c_long)  # fmpz is a slong
    buf = allocate(n + 1)
    try:
        for i, num in enumerate([int(c * den) for c in cs] + [den]):
            if set_int(buf + i * size, str(num).encode("ascii"), 10):
                raise ArithmeticError("FLINT integer conversion failed")
        result = A(0)
        evaluate(result.p, buf, buf + n * size, n, x.p)
        return result
    finally:
        clear(buf, n + 1)


def _roots(coeffs):
    cs = list(map(Q, coeffs))
    den = lcm(*(c.denominator for c in cs))
    return real_roots([int(c * den) for c in cs])


def _univariate(model):
    lo, hi = map(Q, model["bracket"])
    roots = [
        x
        for x in _roots(model["polynomial"])
        if (x - lo).sign() >= 0 and (hi - x).sign() >= 0
    ]
    if len(roots) != 1:
        raise ValueError("Forge univariate bracket did not isolate one distinct root")
    return [[_horner(s, roots[0]) for s in row] for row in model["coordinates"]]


def _triangle_packet(shape, rec):
    path = (
        PROJECT
        / "research/forge_v154/qualification-release"
        / f"TRI{shape['case_number']}"
        / "triangle-census/terminals.json"
    )
    if path.relative_to(PROJECT).as_posix() != rec["source_file"]:
        raise ValueError(
            "Triangle Atlas source is not the expected production terminal"
        )
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != rec["source_sha256"]:
        raise ValueError("Triangle terminal hash differs from the Atlas")
    data = json.loads(raw)
    match = re.fullmatch(r"orbit-(\d+)\.root-(\d+)", rec["source_id"])
    orbit, root = map(int, match.groups())
    kind, opts = data["orbits"][orbit - 1]
    model = data["models"][orbit - 1]
    op = next((g, s) for g, s, k in opts if k == root)
    n = shape["vertex_count"]
    if kind != model["type"] or kind != "proper" or op != (list(range(n)), 1):
        raise ValueError("Unexpected triangle root placement")
    inp = _read(path.parent / "oriented-input.json")
    if (
        inp["original_vertex_labels"] != list(range(n))
        or inp["faces"] != shape["faces"]
    ):
        raise ValueError("Triangle source did not preserve all face labels")
    e = model["existence"]
    if (
        e["representatives"] != list(range(n))
        or e["method"] != "contraction on all distinct edge equations"
    ):
        raise ValueError("Unsupported triangle contraction")
    centers = e["center"]
    anchor = set(shape["faces"][0])
    names = []
    coords = []
    cs = []
    for i in range(n):
        if i in anchor:
            coords.append(centers[str(i)])
        else:
            row = [f"v{i}{a}" for a in "xyz"]
            coords.append(row)
            names.extend(row)
            cs.extend(centers[str(i)])
    equations = [
        " + ".join(f"({x}-({y}))**2" for x, y in zip(coords[i], coords[j])) + " - 2"
        for i, j in e["edges"]
    ]
    return dict(
        parameters=names,
        coordinates=coords,
        equations=equations,
        center=cs,
        radius=e["radius"],
        norm=e["derivative_bound"],
        displacement=e["residual_bound"],
    )


def _implicit(model, sign, unit, source, rec):
    names = model["parameters"]
    centers = model["center"]
    radius = Q(model["radius"])
    norm = Q(model["norm"])
    error = Q(model["displacement"])
    if not (
        0 <= norm < 1
        and 0 <= error
        and error + norm * radius < radius
        and len(names) == len(centers) == len(model["equations"])
    ):
        raise ValueError("Incomplete Forge contraction certificate")

    # The producer's model is itself a Euclidean placement. Recentring it into
    # the Atlas anchor is a proper isometry when sign=+1. A single reflection
    # in this witness frame represents the sign=-1 normalized placement.
    def coordinate(expr, j):
        value = sp.sympify(expr, locals={k: sp.Symbol(k) for k in names})
        if j == 2 and sign == -1:
            value = -value
        if unit:
            value *= sp.sqrt(2) / 2
        return str(value)

    rows = [
        [coordinate(expr, j) for j, expr in enumerate(row)]
        for row in model["coordinates"]
    ]
    return dict(
        identifier=rec["identifier"],
        vertex_count=len(rows),
        vertices=[dict(label=i, coordinates=row) for i, row in enumerate(rows)],
        source=source,
        frame={"name": "Forge algebraic witness frame, unit edges"},
        quality="exact-implicit",
        positive_magnitudes=None,
        constants=[
            dict(
                kind="isolated_real_system",
                names=names,
                equations=model["equations"],
                center=centers,
                radius=str(radius),
                definition="Unique common real zero in the indicated closed rational box (sup norm).",
            )
        ],
        exact=True,
    )


def _explicit_checked(points, shape, rec, sign, triangle=False):
    if triangle:
        q = A(2).sqrt()
        transformed = [[x / q for x in row] for row in points]
    else:
        a, b, _, d = next(f for f in shape["faces"] if len(f) == 4)
        transformed = _basis_points(points, [a, b, d], sign)
    if not _inside(transformed, rec["coordinates_enclosure"]):
        raise ValueError(
            "Exact reconstructed placement differs from the labelled Atlas coordinate boxes"
        )
    # Translation and the two orthogonal frame constructions above are proper.
    # Retain the simpler producer frame, reflecting it just when the verified
    # Atlas pose includes that reflection.
    if triangle:
        return transformed
    return points if sign == 1 else [[x, y, -z] for x, y, z in points]


def recover_enclosed(shape, rec):
    """Return exact rows or attach exact multivariate formulas to EnclosureOnly."""
    group = shape.get("pass_number")
    labels = (
        rec.get("vertex_order")
        or shape.get("vertex_order")
        or list(range(shape["vertex_count"]))
    )
    if labels != list(range(shape["vertex_count"])):
        raise ValueError(
            "The registered producer uses consecutive original vertex labels"
        )
    if group == "eta" and shape["case_number"] == 9700:
        return _recover_snub(shape, rec)
    triangle = group == "iota"
    if triangle:
        model = _triangle_packet(shape, rec)
        sign = 1
        source = "Forge contracted triangle edge equations, bound to the Atlas terminal SHA-256"
    elif group == "theta":
        packet = _square_packets()[str(shape["case_number"])]
        r = packet["records"][rec["source_id"]]
        if packet["faces_sha256"] != _digest(shape["faces"]) or r[
            "box_sha256"
        ] != _digest(rec["coordinates_enclosure"]):
            raise ValueError(
                "Square witness does not match the ordered face list and individual root box"
            )
        if "workspace_file" in packet:
            models = _saved_models(packet["workspace_file"], packet["sha256"])
            model = models[r["model"]]["existence"]
        else:
            model = packet["models"][str(r["model"])]
        sign = r["sign"]
        source = f"Forge {model['method']} ({rec['source_id']})"
        if r.get("perm") and r["perm"] != list(range(shape["vertex_count"])):
            raise ValueError("Unsupported nonidentity label map")
        if "polynomial" in model:
            return _explicit_checked(_univariate(model), shape, rec, sign), source
        if model["method"] == "exact regular-face coordinates":
            pts = [[_evaluate(s, {}) for s in row] for row in model["coordinates"]]
            return _explicit_checked(pts, shape, rec, sign), source
    else:
        raise EnclosureOnly("No certified coordinate source is available for this body")
    from recover_parameters import recognize_parameters

    concrete = recognize_parameters(model)
    if concrete is not None:
        pts = [[_evaluate(s, concrete) for s in row] for row in model["coordinates"]]
        return _explicit_checked(
            pts, shape, rec, sign, triangle
        ), source + " with exact verification of the parameter relations"
    result = _implicit(model, sign, triangle, source, rec)
    raise EnclosureOnly(
        "Algebraic parameters are isolated jointly by the Forge polynomial system",
        result,
    )
