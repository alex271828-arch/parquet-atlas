"""Select simple right-handed coordinate frames and reproduce them exactly.

A group of vertex labels denotes its arithmetic mean. Two groups specify the
vector from the first mean to the second. Three specify a normal by the
ordered cross product of the two vectors from the first mean. Four specify
the cross product of the first chord with the second chord. Floating-point
ranking chooses recipes only. Exact evaluation never uses the proposed
floating-point rotation or infers a symmetry from a tolerance.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from math import sqrt

import numpy as np


@dataclass(frozen=True)
class Frame:
    name: str
    origin: tuple = ()  # Equal-weight average of the means of these groups.
    z: tuple = ()
    x: tuple = ()        # A horizontal reference, projected perpendicular to z.

    def to_dict(self):
        return {"name": self.name, **{key: [list(group) for group in getattr(self, key)]
                                      for key in ("origin", "z", "x")}}

    @classmethod
    def from_dict(cls, data):
        return cls(data['name'], *(tuple(tuple(group) for group in data[key])
                                   for key in ('origin', 'z', 'x')))


def _dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def _mean(rows):
    if len(rows) == 1:
        return rows[0]
    if not rows:
        raise ValueError('An empty group has no centroid')
    return tuple(sum(column[1:], column[0])/len(rows) for column in zip(*rows))


def apply_frame(frame, points):
    """Return triples in input iteration order. Labels index points or mapping keys.

    Algebraic scalars use their own positive sqrt(); floats use math.sqrt().
    The ordered basis is (y cross z, z cross reference, z), normalized by
    positive lengths, so every nonsingular recipe has determinant +1.
    """
    rows = list(points.values()) if isinstance(points, Mapping) else list(points)
    if not rows:
        raise ValueError('A frame needs vertices')

    @lru_cache(maxsize=None)
    def center(group):
        return _mean([points[label] for label in group])

    def vector(recipe):
        groups = [center(group) for group in recipe]
        first = _sub(groups[1], groups[0])
        if len(groups) == 2:
            return first
        if len(groups) == 3:
            return _cross(first, _sub(groups[2], groups[0]))
        if len(groups) == 4:
            return _cross(first, _sub(groups[3], groups[2]))
        raise ValueError('An axis needs two to four point groups')

    origin = None
    if frame.origin:
        origin = _mean([center(group) for group in frame.origin])
    if not frame.z and not frame.x:
        return [_sub(p, origin) if origin is not None else tuple(p) for p in rows]
    if not frame.z or not frame.x:
        raise ValueError('Supply both a primary axis and a horizontal reference')
    def unit(axis):
        n2 = _dot(axis, axis)
        if n2 == 0:
            raise ValueError('Degenerate coordinate frame')
        if n2 == 1:
            return axis
        norm = n2.sqrt() if hasattr(n2, 'sqrt') else sqrt(n2)
        return tuple(component/norm for component in axis)

    z = unit(vector(frame.z))
    reference = vector(frame.x)
    projection = _dot(reference,z)
    x = unit(reference if projection == 0 else
             tuple(v-projection*u for v,u in zip(reference,z)))
    basis = (x,_cross(z,x),z)

    # Repeated coordinate components are common in rigid face gauges. Reuse
    # their products with the same direction cosine, including across vertices.
    def project(axis):
        products = [{}, {}, {}]
        def component(point):
            terms = []
            for direction, val, known in zip(axis,point,products):
                if direction == 0:
                    continue
                if direction == 1:
                    terms.append(val)
                elif direction == -1:
                    terms.append(-val)
                elif hasattr(val, 'text'):
                    key = val.text()
                    if key not in known:
                        known[key] = direction*val
                    terms.append(known[key])
                else:
                    terms.append(direction*val)
            return sum(terms[1:], terms[0])
        offset = component(origin) if origin is not None else 0
        return [component(point)-offset for point in rows]
    return list(zip(*(project(axis) for axis in basis)))


def apply_frame_numeric(frame, points):
    """Evaluate a frame using doubles. Use apply_frame for algebraic certification."""
    if isinstance(points, Mapping):
        points = {k: np.asarray(v, dtype=float) for k, v in points.items()}
    else:
        points = np.asarray(points, dtype=float)
    return np.asarray(apply_frame(frame, points), dtype=float)


def _unit_key(vector):
    length = np.linalg.norm(vector)
    if length < 1e-9:
        return None, None
    unit = vector / length
    # The sign changes the labels of the coordinate axes, not their simplicity.
    pivot = np.flatnonzero(abs(unit) > 1e-8)[0]
    key = tuple(np.rint(np.sign(unit[pivot])*unit*1e6).astype(int))
    return key, unit


def _distinct_count(values, tolerance):
    return int(bool(len(values))) + np.count_nonzero(np.diff(np.sort(values)) > tolerance)


def _score(coords, tolerance=1e-7):
    # Nonrational unsigned magnitudes generally need a named constant. Exact
    # equality is checked later; these buckets only prioritize candidate poses.
    magnitudes = np.abs(coords).ravel()
    simple = np.zeros(len(magnitudes), dtype=bool)
    for denominator in (1, 2, 3, 4, 5, 6, 8, 10, 12):
        simple |= abs(magnitudes-np.rint(denominator*magnitudes)/denominator) < tolerance
    count = _distinct_count(magnitudes[~simple], tolerance)
    all_count = _distinct_count(magnitudes, tolerance)
    return (count, all_count, np.count_nonzero(~simple), np.count_nonzero(magnitudes > tolerance))


def rank_frames(points, faces, *, limit=12):
    """Rank up to ``limit`` geometric recipes for a unit-edge realization.

    ``points`` can be an N×3 array or a mapping from integer vertex labels to
    triples. The cyclic face lists use those labels. Equal-height layers and
    repeated in-plane angles screen potential axes before full frame scoring.
    """
    if limit <= 0:
        return []
    labels = tuple(int(i) for i in points) if isinstance(points, Mapping) else tuple(range(len(points)))
    P = np.array([points[i] for i in labels], dtype=float)
    if P.ndim != 2 or P.shape[1] != 3 or len(P) < 3 or not np.isfinite(P).all():
        raise ValueError('Expected at least three finite 3D vertices')
    pos = dict(zip(labels, P))
    faces = [tuple(int(i) for i in face) for face in faces]
    if any(len(f) < 3 or not set(f).issubset(pos) for f in faces):
        raise ValueError('Invalid face in coordinate-frame input')
    edges = sorted({tuple(sorted((a, b))) for face in faces for a, b in zip(face, face[1:]+face[:1])})
    center = P.mean(axis=0)
    lengths = [np.linalg.norm(pos[a]-pos[b]) for a,b in edges]
    # Some historical references have fairly coarse coordinates. Estimate their
    # noise using the discrepancy among the prescribed equal edge lengths.
    tol = max(1e-7, min(0.005, 5*np.ptp(lengths))) if lengths else 1e-7
    axes = {}
    rays = []
    all_origin = (labels,)

    def add_axis(vec, recipe, name):
        key, unit = _unit_key(vec)
        if key is not None and key not in axes:
            axes[key] = (unit, recipe, name)

    def add_line(vec, recipe, name):
        if np.linalg.norm(vec) > 1e-9:
            rays.append((vec, recipe, name))
            add_axis(vec, recipe, name)

    for face in sorted(faces, key=len, reverse=True):
        a, b, c = face[:3]
        normal = np.cross(pos[b]-pos[a], pos[c]-pos[a])
        add_axis(normal, ((a,), (b,), (c,)), f'{len(face)}-gon normal')
        location = np.mean([pos[i] for i in face], axis=0)
        add_line(location-center, (labels, face), 'face center')
    for a, b in edges:
        add_line(pos[b]-pos[a], ((a,), (b,)), 'edge')
        add_line((pos[a]+pos[b])/2-center, (labels, (a,b)), 'edge midpoint')
    for a in labels:
        add_line(pos[a]-center, (labels, (a,)), 'vertex radius')

    edge_dirs = {}
    for a,b in edges:
        key, unit = _unit_key(pos[b]-pos[a])
        if key is not None:
            edge_dirs.setdefault(key, (a,b,unit))
    directions = list(edge_dirs.values())
    for i,(a,b,u) in enumerate(directions):
        for c,d,v in directions[i+1:]:
            if abs(u@v) < tol:
                add_line(np.cross(u,v), ((a,), (b,), (c,), (d,)), 'normal to perpendicular edges')

    # A clipped or augmented solid can retain a simple coordinate origin
    # away from its vertex centroid. Find points shared by several antipodal
    # segments. One labelled segment suffices to reproduce the origin exactly.
    midpoints = {}
    parallels = {}
    for i, a in enumerate(labels):
        for b in labels[i+1:]:
            middle = (pos[a]+pos[b])/2
            key = tuple(np.rint((middle-center)/tol).astype(int))
            if key not in midpoints:
                midpoints[key] = [0, (a,b), middle]
            midpoints[key][0] += 1
            delta = pos[b]-pos[a]
            key, _ = _unit_key(delta)
            if key is not None:
                if key not in parallels:
                    parallels[key] = [0, (a,b), delta]
                parallels[key][0] += 1
    for votes, (a,b), delta in sorted(parallels.values(), key=lambda entry: -entry[0]):
        if votes >= 2:
            add_line(delta, ((a,), (b,)), 'parallel vertex chords')

    origins = [('vertex centroid', all_origin, center)]
    popular = sorted(midpoints.values(), key=lambda entry: (-entry[0], np.linalg.norm(entry[2]-center)))
    for votes, group, middle in popular:
        if votes < 3 or len(origins) >= 4:
            break
        if not any(np.max(abs(middle-v)) < tol for _,_,v in origins):
            origins.append(('common chord midpoint', (group,), middle))
            for a,b in edges:
                add_line((pos[a]+pos[b])/2-middle, (group,(a,b)), 'edge midpoint')
            for a in labels:
                add_line(pos[a]-middle, (group,(a,)), 'vertex radius')

    raw = Frame('original frame')
    candidates = []
    # Avoid filling the shortlist with symmetry-equivalent label permutations.
    seen = set()

    def keep(frame, coords):
        # Magnitude multisets per column remove sign and axis permutations.
        unsigned = np.rint(np.abs(coords)/tol).astype(np.int64)
        signature = tuple(sorted(column.tobytes() for column in np.sort(unsigned, axis=0).T))
        if signature not in seen:
            seen.add(signature)
            candidates.append((_score(coords, tol), len(candidates), frame))

    keep(raw, P)
    keep(Frame('original axes at vertex centroid', all_origin), P-center)
    if not rays:
        return [row[2] for row in sorted(candidates)[:limit]]
    # Among parallel projections prefer a reference involving just a few
    # labels. Its algebraic reconstruction often has much smaller intermediates.
    rays.sort(key=lambda ray:sum(map(len,ray[1])))
    ray_vectors = np.stack([v for v, _, _ in rays])
    centered = P-center

    def layer_score(axis):
        unit = axis[0]
        heights = centered@unit
        distinct = _distinct_count(heights,tol)
        unsigned = min(_distinct_count(abs(heights-(v-center)@unit),tol) for _,_,v in origins)
        return unsigned, distinct

    # Starting with axes of low layer count captures polygonal rotations and
    # reflection planes. Several tied axes may be symmetry-equivalent; screening
    # their scalar heights alone would lose axes with different in-plane shapes.
    shortlist = []
    profiles = set()
    for axis in sorted(axes.values(), key=layer_score):
        # Equivalent axes in a highly symmetric body have the same projection
        # multiset and should not crowd out geometrically different choices.
        projected = np.sort(np.rint((centered@axis[0])/tol).astype(int))
        profile = min(projected.tobytes(), (-projected[::-1]).tobytes())
        if profile not in profiles:
            profiles.add(profile)
            shortlist.append(axis)
        if len(shortlist) >= max(12, min(24, limit*2)):
            break
    for z, z_recipe, z_name in shortlist:
        heights = P@z
        lo, hi = np.min(heights), np.max(heights)
        low = tuple(i for i, h in zip(labels, heights) if h-lo < tol)
        high = tuple(i for i, h in zip(labels, heights) if hi-h < tol)
        centers = list(origins)
        lower = np.mean([pos[i] for i in low], axis=0)
        upper = np.mean([pos[i] for i in high], axis=0)
        for name, recipe, offset in [('mid-layer origin', (low,high), (lower+upper)/2),
                                     ('lower layer origin', (low,), lower),
                                     ('upper layer origin', (high,), upper)]:
            if not any(np.max(abs(offset-v)) < 1e-8 for _,_,v in centers):
                centers.append((name, recipe, offset))
        x_vectors = ray_vectors - (ray_vectors@z)[:,None]*z
        lengths = np.linalg.norm(x_vectors, axis=1)
        valid = np.flatnonzero(lengths > 1e-8)
        if not len(valid):
            continue
        # Rotating x through π/2 only exchanges axes and signs. Relative angles
        # may therefore be compared modulo π/2 without storing any float angle.
        ref = x_vectors[valid[0]] / lengths[valid[0]]
        side = np.cross(z, ref)
        angles = np.arctan2(x_vectors[valid]@side, x_vectors[valid]@ref)
        phase = np.exp(4j*angles)
        used_phases = set()
        # Prefer a vector already perpendicular to z over a nontrivial
        # projection with the same in-plane direction and recipe size.
        ray_order = sorted(zip(valid, phase),
                           key=lambda item:(sum(map(len,rays[item[0]][1])),
                                            abs(ray_vectors[item[0]]@z)>1e-8))
        for i, a in ray_order:
            key = (round(a.real, 6),round(a.imag, 6))
            if key in used_phases:
                continue
            used_phases.add(key)
            x = x_vectors[i]/lengths[i]
            basis = np.stack((x, np.cross(z, x), z), axis=1)
            _, x_recipe, x_name = rays[i]
            for center_name, origin, offset in centers:
                name = f'{z_name}, {x_name}, {center_name}'
                keep(Frame(name, origin, z_recipe, x_recipe), (P-offset)@basis)
    ordered = sorted(candidates)
    # A rational magnitude such as 1/2 usually costs no named constant. A
    # second convention favors fewer magnitudes of any kind. Retain the best
    # proposal from both when those objectives select different frames.
    def total_magnitudes(row):
        (irrational, distinct, nonrational_entries, nonzero), order, _ = row
        return distinct-int(nonzero < P.size), irrational, nonrational_entries, order
    fewest = min(candidates, key=total_magnitudes)
    result = [ordered[0]]
    if fewest != result[0]:
        result.append(fewest)
    result.extend(row for row in ordered[1:] if row!=fewest)
    return [row[2] for row in result[:limit]]
