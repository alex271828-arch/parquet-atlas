"""Exact vertex tables for two regular odd rings and optional square pyramids.

Use the supplied Cartesian points to determine the pose and every sign. Only
the identities for a unit regular polygon enter the dictionary of constants.
"""

from copy import deepcopy
from functools import lru_cache

from atlas_api import A, Frame, apply_frame, cosine, describe_values


@lru_cache(maxsize=3)
def _ring(n):
    """Tabulate R cos(jπ/n), R sin(jπ/n) in the first quadrant."""
    q = cosine(1, n)
    s = (1 - q * q).sqrt()
    radius = 1 / (2 * s)
    root = describe_values([q])[q.text()]
    constants = [
        dict(root, name="q", kind="root", approximate=float(q)),
        {"name": "s", "expression": "sqrt(1 - q**2)"},
        {"name": "R", "expression": "1/(2*s)"},
        {"name": "c1", "expression": "R*q"},
    ]
    # Scaled Chebyshev recurrences. The first two positive sine terms
    # are R sin(π/n) = 1/2 and R sin(2π/n) = q.
    terms = [("R", radius), ("c1", radius * q), ("1/2", A(1) / 2), ("q", q)]
    for prefix, start, pair in (("c", 2, terms[:2]), ("d", 3, terms[2:])):
        (a, u), (b, v) = pair
        for j in range(start, n // 2 + 1):
            name = f"{prefix}{j}"
            expression = "2*q**2 - 1/2" if b == "q" else f"2*q*{b} - {a}"
            constants.append({"name": name, "expression": expression})
            a, b = b, name
            u, v = v, 2 * q * v - u
            terms.append((name, v))
    return constants, terms, q, s


@lru_cache(maxsize=9)
def _dictionary(n, scale):
    """Index by exact FLINT encodings. A lookup requires equality, not proximity."""
    _, terms, q, s = _ring(n)
    # The midpoint of a side panel is Rq from the axis. A pyramid
    # displaces its tip by ±1/√2, hence the radial scale q ± s√2.
    factor = {"": 1, "a": q + s * A(2).sqrt(), "b": q - s * A(2).sqrt()}[scale]
    table = {A(0).text(): "0"}
    for name, value in terms:
        expr = name
        if scale:
            expr = f"{scale}/2" if name == "1/2" else f"{scale}*{name}"
        scaled = factor * value
        table[scaled.text()] = expr
        table[(-scaled).text()] = "-" + expr
    return table


def present_ring(faces, rows):
    """Return a unit-edge presentation, or None for the generic frame search.

    The label order and handedness are preserved by apply_frame. A chord
    chosen as x direction makes each horizontal component a signed multiple
    of one of the first-quadrant terms. Its exact value selects the formula.
    """
    n = max(map(len, faces), default=0)
    if n not in (7, 9, 11):
        return None
    rings = tuple(tuple(f) for f in faces if len(f) == n)
    if len(rings) != 2 or set(rings[0]).intersection(rings[1]):
        return None
    frame = Frame(f"{n}-gon axis and base edge", rings, rings, ((rings[0][0],), (rings[0][1],)))
    try:
        points = apply_frame(frame, rows)
    except ValueError:  # Centroids can coincide on unrelated maps.
        return None
    constants, _, q, _ = _ring(n)
    constants = deepcopy(constants)
    half = A(1) / 2
    zname = "1/2"
    if points[rings[1][0]][2] != half:
        half = (1 - 1 / (2 + 2 * q)).sqrt() / 2
        zname = "h/2"
        constants.append({"name": "h", "expression": "sqrt(1 - 1/(2 + 2*q))"})
    levels = {
        i: (sign * half, "-" + zname if sign < 0 else zname)
        for sign, face in zip((-1, 1), rings)
        for i in face
    }
    used = set()
    vertices = []
    for i, (x, y, z) in enumerate(points):
        level, zexpr = levels.get(i, (0, "0"))
        if z != level:
            return None
        xt, yt = x.text(), y.text()
        for scale in ("",) if i in levels else ("a", "b"):
            table = _dictionary(n, scale)
            if xt in table and yt in table:
                used.add(scale)
                vertices.append({"label": i, "coordinates": [table[xt], table[yt], zexpr]})
                break
        else:
            return None
    for name, sign in (("a", "+"), ("b", "-")):
        if name in used:
            constants.append({"name": name, "expression": f"q {sign} s*sqrt(2)"})
    return {
        "frame": frame.to_dict(),
        "constants": constants,
        "vertices": vertices,
        "quality": "exact",
        "unit_edge": True,
    }
