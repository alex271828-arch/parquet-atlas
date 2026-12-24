"""Select simple right-handed coordinate frames and reproduce them exactly.

A group of vertex labels denotes its arithmetic mean. Two groups specify the
vector from the first mean to the second. Three specify a normal by the
ordered cross product of the two vectors from the first mean. Four specify
the cross product of the first chord with the second chord. Floating-point
ranking chooses recipes only. Exact evaluation never uses the proposed
floating-point rotation or infers a symmetry from a tolerance.
"""

from copy import deepcopy
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from srp.exact.algebraic import A, cosine

from .constants import describe_values, present


@dataclass(frozen=True)
class Frame:
    name: str
    origin: tuple = ()  # Equal-weight average of the means of these groups.
    z: tuple = ()
    x: tuple = ()  # A horizontal reference, projected perpendicular to z.

    def to_dict(self):
        return {
            "name": self.name,
            **{
                key: [list(group) for group in getattr(self, key)]
                for key in ("origin", "z", "x")
            },
        }

    @classmethod
    def from_dict(cls, data):
        return cls(
            data["name"],
            *(tuple(tuple(group) for group in data[key]) for key in ("origin", "z", "x")),
        )


def present_in_frame(rows, faces):
    """Choose a compact exact presentation without changing vertex order."""
    ring = present_ring(faces, rows)
    if ring is not None:
        return ring

    edges = sorted({tuple(sorted((a, b))) for f in faces for a, b in zip(f, f[1:] + f[:1])})
    points = np.array([[float(t) for t in p] for p in rows])
    # Reject an alternative that introduces an unnecessarily high degree.
    degree_limit = max(16, max(t.degree() for p in rows for t in p))
    best = None
    estimate_limit = None
    for frame, estimate in _shortlist(points, faces, edges):
        # Skip costly alternatives once a short radical table is available.
        if estimate_limit is not None and estimate > estimate_limit:
            continue
        try:
            xyz = apply_frame(frame, rows)
        except ValueError:
            continue  # A proposed axis vanished in exact arithmetic.
        degree = max(t.degree() for row in xyz for t in row)
        if degree > degree_limit:
            continue
        result = present(xyz, edges=edges)
        constants = result["constants"]
        roots = sum(c.get("kind") == "root" for c in constants)
        # Prefer one shared generator to several independent root definitions.
        cost = result["score"] + 24 * max(0, roots - 1)
        score = (cost, degree, len(constants))
        if best is None or score < best[0]:
            best = (score, result, frame)
            estimate_limit = None if roots else max(10, 2 * len(constants) + 2)
    if best is None:
        raise ArithmeticError("No exact frame was available")
    _, result, frame = best
    return {
        "quality": "exact",
        "frame": frame.to_dict(),
        "constants": result["constants"],
        "vertices": [
            {"label": i, "coordinates": list(v)} for i, v in enumerate(result["coordinates"])
        ],
    }


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _mean(rows):
    if len(rows) == 1:
        return rows[0]
    if not rows:
        raise ValueError("An empty group has no centroid")
    return tuple(sum(column[1:], column[0]) / len(rows) for column in zip(*rows))


def apply_frame(frame, rows):
    """Reconstruct a right-handed orthonormal basis from exact Swift rows.

    Project the reference perpendicular to z and normalize it to get x.
    The choice y = z × x then gives determinant +1.
    """
    if not rows:
        raise ValueError("A frame needs vertices")

    @lru_cache(maxsize=None)
    def center(group):
        return _mean([rows[label] for label in group])

    def vector(recipe):
        if not 2 <= len(recipe) <= 4:
            raise ValueError("An axis needs two to four point groups")
        groups = [center(group) for group in recipe]
        first = _sub(groups[1], groups[0])
        if len(groups) == 2:
            return first
        if len(groups) == 3:
            return _cross(first, _sub(groups[2], groups[0]))
        return _cross(first, _sub(groups[3], groups[2]))

    origin = None
    if frame.origin:
        origin = _mean([center(group) for group in frame.origin])
    if not frame.z and not frame.x:
        return [_sub(p, origin) if origin is not None else tuple(p) for p in rows]
    if not frame.z or not frame.x:
        raise ValueError("Supply both a primary axis and a horizontal reference")

    def unit(axis):
        n2 = _dot(axis, axis)
        if n2 == 0:
            raise ValueError("Degenerate coordinate frame")
        if n2 == 1:
            return axis
        norm = n2.sqrt()
        return tuple(component / norm for component in axis)

    z = unit(vector(frame.z))
    reference = vector(frame.x)
    projection = _dot(reference, z)
    x = unit(
        reference
        if projection == 0
        else tuple(v - projection * u for v, u in zip(reference, z))
    )
    basis = (x, _cross(z, x), z)

    # Include the origin in the same projection. Each nontrivial direction
    # cosine requires one product per distinct exact value in that column.
    columns = tuple(zip(*rows)) if origin is None else tuple(zip(origin, *rows))

    def scaled(column, direction):
        if direction == 1:
            return column
        if direction == -1:
            return [-value for value in column]
        products = {}
        result = []
        for value in column:
            key = value.text()
            if key not in products:
                products[key] = direction * value
            result.append(products[key])
        return result

    def project(axis):
        terms = [scaled(col, d) for col, d in zip(columns, axis) if d != 0]
        values = [sum(v[1:], v[0]) for v in zip(*terms)]
        if origin is None:
            return values
        return [v - values[0] for v in values[1:]]

    return list(zip(*(project(axis) for axis in basis)))


def _unit_key(vector):
    length = np.linalg.norm(vector)
    if length < 1e-9:
        return None, None
    unit = vector / length
    # Identify antipodal directions for the numerical ranking.
    pivot = np.flatnonzero(abs(unit) > 1e-8)[0]
    key = tuple(np.rint(np.sign(unit[pivot]) * unit * 1e6).astype(int))
    return key, unit


def _distinct_count(values, tolerance):
    return int(bool(len(values))) + np.count_nonzero(np.diff(np.sort(values)) > tolerance)


def _score(coords, tolerance):
    # Count magnitudes likely to need a named constant. Exact equality is
    # checked after choosing the frame.
    magnitudes = np.abs(coords).ravel()
    simple = np.zeros(len(magnitudes), dtype=bool)
    for denominator in (1, 2, 3, 4, 5, 6, 8, 10, 12):
        simple |= abs(magnitudes - np.rint(denominator * magnitudes) / denominator) < tolerance
    count = _distinct_count(magnitudes[~simple], tolerance)
    all_count = _distinct_count(magnitudes, tolerance)
    return (
        count,
        all_count,
        np.count_nonzero(~simple),
        np.count_nonzero(magnitudes > tolerance),
    )


def _directions(P, faces, edges, center, labels, tol):
    """Collect axis and origin recipes from face normals, edges and chords."""
    axes = {}
    rays = []

    def add_line(vec, recipe, name):
        key, unit = _unit_key(vec)
        if key is not None:
            rays.append((vec, recipe, name))
            axes.setdefault(key, (unit, recipe, name))
        return key, unit

    for face in sorted(faces, key=len, reverse=True):
        a, b, c = face[:3]
        key, normal = _unit_key(np.cross(P[b] - P[a], P[c] - P[a]))
        if key is not None:
            axes.setdefault(key, (normal, ((a,), (b,), (c,)), f"{len(face)}-gon normal"))
        add_line(P[list(face)].mean(axis=0) - center, (labels, tuple(face)), "face center")

    edge_dirs = {}
    for a, b in edges:
        key, unit = add_line(P[b] - P[a], ((a,), (b,)), "edge")
        if key is not None:
            edge_dirs.setdefault(key, (a, b, unit))
        add_line((P[a] + P[b]) / 2 - center, (labels, (a, b)), "edge midpoint")
    for a in labels:
        add_line(P[a] - center, (labels, (a,)), "vertex radius")

    directions = list(edge_dirs.values())
    for i, (a, b, u) in enumerate(directions):
        for c, d, v in directions[i + 1 :]:
            if abs(u @ v) < tol:
                add_line(
                    np.cross(u, v), ((a,), (b,), (c,), (d,)), "normal to perpendicular edges"
                )

    # A clipped or augmented solid can retain a simple coordinate origin
    # away from its vertex centroid. Find points shared by several antipodal
    # segments. One labelled segment suffices to reproduce the origin exactly.
    midpoints = {}
    parallels = {}
    for i, a in enumerate(labels):
        for b in labels[i + 1 :]:
            middle = (P[a] + P[b]) / 2
            key = tuple(np.rint((middle - center) / tol).astype(int))
            if key not in midpoints:
                midpoints[key] = [0, (a, b), middle]
            midpoints[key][0] += 1
            delta = P[b] - P[a]
            key, _ = _unit_key(delta)
            if key is not None:
                if key not in parallels:
                    parallels[key] = [0, (a, b), delta]
                parallels[key][0] += 1
    for votes, (a, b), delta in sorted(parallels.values(), key=lambda entry: -entry[0]):
        if votes >= 2:
            add_line(delta, ((a,), (b,)), "parallel vertex chords")

    origins = [("vertex centroid", (labels,), center)]
    popular = sorted(
        midpoints.values(), key=lambda entry: (-entry[0], np.linalg.norm(entry[2] - center))
    )
    for votes, group, middle in popular:
        if votes < 3 or len(origins) >= 4:
            break
        if not any(np.max(abs(middle - v)) < tol for _, _, v in origins):
            origins.append(("common chord midpoint", (group,), middle))
            for a, b in edges:
                add_line((P[a] + P[b]) / 2 - middle, (group, (a, b)), "edge midpoint")
            for a in labels:
                add_line(P[a] - middle, (group, (a,)), "vertex radius")

    return axes.values(), rays, origins


def _shortlist(P, faces, edges):
    """Screen by layer counts, then rank at most three frames plus the source.

    The tolerance only groups approximate proposals from unit-edge coordinates.
    Algebraic verification of the selected frame uses no tolerance.
    """
    if P.ndim != 2 or P.shape[1] != 3 or len(P) < 3 or not np.isfinite(P).all():
        raise ValueError("Expected at least three finite 3D vertices")
    tol = 1e-7
    labels = tuple(range(len(P)))
    center = P.mean(axis=0)
    axes, rays, origins = _directions(P, faces, edges, center, labels, tol)

    candidates = []
    # Avoid filling the shortlist with symmetry-equivalent label permutations.
    seen = set()

    def keep(frame, coords):
        # Magnitude multisets per column remove sign and axis permutations.
        unsigned = np.rint(np.abs(coords) / tol).astype(np.int64)
        signature = tuple(sorted(column.tobytes() for column in np.sort(unsigned, axis=0).T))
        if signature not in seen:
            seen.add(signature)
            candidates.append((_score(coords, tol), len(candidates), frame))

    keep(Frame("original frame"), P)
    keep(Frame("original axes at vertex centroid", (labels,)), P - center)
    # Among parallel projections prefer a reference involving just a few
    # labels. Its algebraic reconstruction often has much smaller intermediates.
    rays.sort(key=lambda ray: sum(map(len, ray[1])))
    ray_vectors = np.stack([v for v, _, _ in rays])
    centered = P - center

    def layer_score(axis):
        unit = axis[0]
        heights = centered @ unit
        distinct = _distinct_count(heights, tol)
        unsigned = min(
            _distinct_count(abs(heights - (v - center) @ unit), tol) for _, _, v in origins
        )
        return unsigned, distinct

    # Starting with axes of low layer count captures polygonal rotations and
    # reflection planes. Compare full profiles to split ties in the layer count.
    shortlist = []
    profiles = set()
    for axis in sorted(axes, key=layer_score):
        # Equivalent axes in a highly symmetric body have the same projection
        # multiset and should not crowd out geometrically different choices.
        projected = np.sort(np.rint((centered @ axis[0]) / tol).astype(int))
        profile = min(projected.tobytes(), (-projected[::-1]).tobytes())
        if profile not in profiles:
            profiles.add(profile)
            shortlist.append(axis)
        if len(shortlist) >= 12:
            break
    for z, z_recipe, z_name in shortlist:
        heights = P @ z
        lo, hi = np.min(heights), np.max(heights)
        low = tuple(i for i, h in zip(labels, heights) if h - lo < tol)
        high = tuple(i for i, h in zip(labels, heights) if hi - h < tol)
        centers = list(origins)
        lower = P[list(low)].mean(axis=0)
        upper = P[list(high)].mean(axis=0)
        for name, recipe, offset in [
            ("mid-layer origin", (low, high), (lower + upper) / 2),
            ("lower layer origin", (low,), lower),
            ("upper layer origin", (high,), upper),
        ]:
            if not any(np.max(abs(offset - v)) < 1e-8 for _, _, v in centers):
                centers.append((name, recipe, offset))
        # Rowwise dot products of three-vectors. Reuse each height when
        # preferring rays already in the plane perpendicular to z.
        heights = np.einsum("ij,j->i", ray_vectors, z)
        x_vectors = ray_vectors - heights[:, None] * z
        lengths = np.linalg.norm(x_vectors, axis=1)
        valid = np.flatnonzero(lengths > 1e-8)
        if not len(valid):
            continue
        # Rotating x through π/2 only exchanges axes and signs. Relative angles
        # may therefore be compared modulo π/2 without storing any float angle.
        ref = x_vectors[valid[0]] / lengths[valid[0]]
        side = np.cross(z, ref)
        rays_in_plane = x_vectors[valid]
        angles = np.arctan2(
            np.einsum("ij,j->i", rays_in_plane, side),
            np.einsum("ij,j->i", rays_in_plane, ref),
        )
        phase = np.exp(4j * angles)
        used_phases = set()
        # Prefer a vector already perpendicular to z over a nontrivial
        # projection with the same in-plane direction and recipe size.
        ray_order = sorted(
            zip(valid, phase),
            key=lambda item: (
                sum(map(len, rays[item[0]][1])),
                abs(heights[item[0]]) > 1e-8,
            ),
        )
        for i, a in ray_order:
            key = (round(a.real, 6), round(a.imag, 6))
            if key in used_phases:
                continue
            used_phases.add(key)
            x = x_vectors[i] / lengths[i]
            basis = np.stack((x, np.cross(z, x), z), axis=1)
            _, x_recipe, x_name = rays[i]
            for center_name, origin, offset in centers:
                name = f"{z_name}, {x_name}, {center_name}"
                keep(Frame(name, origin, z_recipe, x_recipe), (P - offset) @ basis)
    ordered = sorted(candidates)

    # A rational magnitude such as 1/2 usually costs no named constant. A
    # second convention favors fewer magnitudes of any kind. Retain the best
    # proposal from both when those objectives select different frames.
    def total_magnitudes(row):
        (irrational, distinct, nonrational_entries, nonzero), order, _ = row
        return distinct - int(nonzero < P.size), irrational, nonrational_entries, order

    fewest = min(candidates, key=total_magnitudes)
    selected = ordered[:3]
    if fewest not in selected[:2]:
        selected.insert(1, fewest)
        selected.pop()
    if candidates[0] not in selected:
        selected.append(candidates[0])  # Include Swift's original frame.
    return [(frame, score[0]) for score, _, frame in selected]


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
    """Index horizontal components by exact FLINT root encodings."""
    _, terms, q, s = _ring(n)
    # The midpoint of a side panel is Rq from the axis. A pyramid
    # displaces its tip by ±1/√2, hence the radial scale q ± s√2.
    if scale:
        offset = s * A(2).sqrt()
        factor = q + offset if scale == "a" else q - offset
    table = {A(0).text(): "0"}
    for name, value in terms:
        if scale:
            name = f"{scale}/2" if name == "1/2" else f"{scale}*{name}"
            value = factor * value
        table[value.text()] = name
        table[(-value).text()] = "-" + name
    return table


def present_ring(faces, rows):
    """Try two regular odd rings with optional square pyramids on the sides.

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
