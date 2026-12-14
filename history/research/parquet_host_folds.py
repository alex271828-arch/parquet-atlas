"""Exact convex spherical links and a constructive 3D realization test.

Facet rings are consistently oriented before computing their boundary edge
directions. Trivalent links determine every incident fold. A quadrivalent
link with one known fold, or a five-valent link with two, can be cut into
spherical triangles. A connected
network of known folds across facets determines their orientations up to
a rigid motion. Only contradictions independent of the trial lengths
exclude a map. Failure of a particular trial metric leaves it undecided.
"""
from collections import defaultdict, deque
from functools import lru_cache

from parquet_f_cap_witnesses import oriented_faces
from parquet_mixed_chains import REAL
from parquet_rim10_realization import exact_expression
from parquet_sixty_q27_exact_read import read_exact


def _edge(v, w):
    return (v, w) if v < w else (w, v)


def _minus(a, b):
    return tuple(x-y for x, y in zip(a, b))


def _dot(a, b):
    return sum((x*y for x, y in zip(a, b)), REAL(0))


def _cross(a, b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def _combine(x, a, y, b):
    return tuple(x*u+y*v for u, v in zip(a, b))


class _Impossible(Exception):
    """The prescribed angular data have no locally strictly convex realization."""


@lru_cache(maxsize=8)
def _trig(degree):
    if degree == 60:
        return REAL(1)/2, REAL(3).sqrt()/2
    if degree == 120:
        return -REAL(1)/2, REAL(3).sqrt()/2
    if degree == 90:
        return REAL(0), REAL(1)
    if degree == 108:
        c = (1-REAL(5).sqrt())/4
        return c, (1-c*c).sqrt()
    raise ValueError(f"Unsupported corner angle {degree}")


def _sine(cosine):
    if not REAL.lt(-1, cosine) or not REAL.lt(cosine, 1):
        raise _Impossible("degenerate or impossible convex spherical triangle")
    return (1-cosine*cosine).sqrt()


def _spherical_angle(left, right, opp_cos):
    c = (opp_cos-left[0]*right[0])/(left[1]*right[1])
    return c, _sine(c)


def _sum_angles(left, right):
    c, s = left
    d, t = right
    if not REAL.gt(c*t+s*d, 0):
        raise _Impossible("sum of spherical subangles is not strictly below pi")
    return c*d-s*t


def _subtract_angle(total, part):
    c, s = total, _sine(total)
    d, t = part
    if not REAL.gt(s*d-c*t, 0):
        raise _Impossible("a convex spherical diagonal falls outside the vertex angle")
    return c*d+s*t


def _star_folds(vertices, side_angles, folds):
    """Cut off spherical ears until the remaining polygon is a triangle.

    A strictly convex vertex link lies in an open hemisphere. Thus each
    diagonal is interior, both pieces use their shorter geodesic edges,
    and their local subangles add without reflection ambiguity.
    """
    if len(folds) < len(vertices) - 3:
        return []

    def solve(rays, sides, prescribed):
        n = len(rays)
        if n == 3:
            return {v: _spherical_angle(sides[i-1], sides[i], sides[(i+1)%3][0])[0]
                    for i, v in enumerate(rays)}
        tip = next(v for v in rays if v in prescribed)
        i = rays.index(tip)
        rays = rays[i:] + rays[:i]
        sides = sides[i:] + sides[:i]
        a, b = sides[0], sides[-1]
        h = a[0]*b[0] + a[1]*b[1]*prescribed[tip]
        diag = h, _sine(h)
        ear = {rays[1]: _spherical_angle(a, diag, b[0]),
               rays[-1]: _spherical_angle(b, diag, a[0])}
        rest = dict(prescribed)
        del rest[tip]
        for v, offset in ear.items():
            if v in rest:
                rest[v] = _subtract_angle(rest[v], offset)
        answer = solve(rays[1:], sides[1:-1] + [diag], rest)
        for v, offset in ear.items():
            c = answer[v]
            answer[v] = _sum_angles((c, _sine(c)), offset)
        answer[tip] = prescribed[tip]
        return answer

    return list(solve(vertices, [_trig(a) for a in side_angles], folds).items())


def _folds(faces, seeds):
    corners = defaultdict(dict)
    for ring, angles in faces:
        for i, v in enumerate(ring):
            corners[v][ring[i-1]] = ring[(i+1)%len(ring)], angles[i]
    stars = {}
    for v, around in corners.items():
        a = min(around)
        neighbors, sides = [], []
        for _ in around:
            neighbors.append(a)
            a, value = around[a]
            sides.append(value)
        if len(set(neighbors)) != len(around) or a != neighbors[0]:
            raise ValueError("Input vertex link is not a cycle")
        stars[v] = (neighbors, sides)

    folds = dict(seeds)
    queue = deque(v for v, (neighbors, _) in stars.items()
                  if len(neighbors) == 3 or any(_edge(v, w) in folds for w in neighbors))
    settled = set()
    while queue:
        v = queue.popleft()
        if v in settled:
            continue
        neighbors, sides = stars[v]
        known = {w: folds[_edge(v, w)] for w in neighbors if _edge(v, w) in folds}
        try:
            solved = _star_folds(neighbors, sides, known)
        except _Impossible as exc:
            raise _Impossible(f"vertex {v}: {exc}") from exc
        if not solved:
            continue
        settled.add(v)
        for w, angle in solved:
            e = _edge(v, w)
            if e in folds and folds[e] != angle:
                raise _Impossible(f"ends of edge {e} require distinct dihedrals")
            if e not in folds:
                folds[e] = angle
                if len(stars[w][0]) >= 4:
                    queue.append(w)
    return folds


def _face_frame(ring, angles, entering, direction, normal):
    start = ring.index(entering)
    dirs = []
    first = direction
    for step in range(len(ring)):
        dirs.append(direction)
        i = (start+step+1) % len(ring)
        c, s = _trig(angles[i])
        direction = _combine(-c, direction, s, _cross(normal, direction))
    if direction != first:
        raise _Impossible("exterior turns of a facet do not close")
    return normal, {ring[(start+j)%len(ring)]: d for j, d in enumerate(dirs)}


def _directions(faces, folds):
    opposite = {(v, ring[(i+1)%len(ring)]): f for f, (ring, _) in enumerate(faces) for i, v in enumerate(ring)}
    frames = {}
    implied = {}
    components = 0
    for seed, (ring, angles) in enumerate(faces):
        if seed in frames:
            continue
        components += 1
        normal = (REAL(0), REAL(0), REAL(1))
        frames[seed] = _face_frame(ring, angles, ring[0], (REAL(1), REAL(0), REAL(0)), normal)
        todo = [seed]
        reached = {seed}
        while todo:
            i = todo.pop()
            normal, dirs = frames[i]
            ring = faces[i][0]
            for j, v in enumerate(ring):
                w = ring[(j+1)%len(ring)]
                e = _edge(v, w)
                if e not in folds:
                    continue
                k = opposite[w, v]
                base = dirs[v]
                inward = _cross(normal, base)
                c = folds[e]
                rotated = _combine(-c, normal, -_sine(c), inward)
                backwards = tuple(-x for x in base)
                if k in frames:
                    held, other_dirs = frames[k]
                    if held != rotated or other_dirs[w] != backwards:
                        raise _Impossible(f"forced fold cycle is inconsistent along edge {e}")
                else:
                    frames[k] = _face_frame(*faces[k], w, backwards, rotated)
                    reached.add(k)
                    todo.append(k)
        # Once both sides of a free edge belong to this component, the
        # transported frames must still match and place the interior below
        # each outward supporting plane.
        for i in reached:
            ring = faces[i][0]
            n, dirs = frames[i]
            for j, v in enumerate(ring):
                w = ring[(j+1)%len(ring)]
                k = opposite[w, v]
                if k not in reached or i > k:
                    continue
                other, rev = frames[k]
                if dirs[v] != tuple(-x for x in rev[w]) or not REAL.lt(_dot(other, _cross(n, dirs[v])), 0):
                    raise _Impossible(f"transported facets cannot meet convexly at edge {_edge(v,w)}")
                if _edge(v, w) not in folds:
                    implied[_edge(v, w)] = -_dot(n, other)
    return (frames if components == 1 else None), implied


def _verify(faces, points):
    """Test exact planarity, strict support, convexity of each cyclic facet,
    and actual corner angles. Accept the globally outward orientation only.
    """
    checks = dict(corner_angles=0, strict_vertex_facet_supports=0)
    for ring, angles in faces:
        face_vertices = set(ring)
        p, q, r = (points[v] for v in ring[:3])
        n = _cross(_minus(q, p), _minus(r, p))
        for i, point in enumerate(points):
            h = _dot(n, _minus(point, p))
            if i in face_vertices:
                if h != 0:
                    raise ValueError("point outside its facet plane")
            else:
                if not REAL.lt(h, 0):
                    raise ValueError("strict facet support failed")
                checks["strict_vertex_facet_supports"] += 1
        for i, v in enumerate(ring):
            w = ring[(i+1)%len(ring)]
            before, after = _minus(points[ring[i-1]], points[v]), _minus(points[w], points[v])
            product = _dot(before, before)*_dot(after, after)
            if not REAL.gt(product, 0) or _dot(before, after) != _trig(angles[i])[0]*product.sqrt():
                raise ValueError("corner angle failed")
            for b in face_vertices-{v,w}:
                if not REAL.gt(_dot(n, _cross(after, _minus(points[b], points[v]))), 0):
                    raise ValueError("facet cycle is not strictly convex")
            checks["corner_angles"] += 1
    return checks


def verify_fold_geometry(facets, geometry):
    if geometry.get("coordinate_format") != "flint-fexpr":
        raise ValueError("Expected FLINT algebraic coordinates")
    faces = oriented_faces(facets)
    points = [tuple(read_exact(s) for s in p) for p in geometry["coordinates"]]
    if any(len(p) != 3 for p in points) or {j for ring, _ in faces for j in ring} != set(range(len(points))):
        raise ValueError("Incorrect vertex or coordinate count")
    return _verify(faces, points)


def resolve_folds(facets, edge_lengths=None):
    """Return a realized/excluded geometry, or None if this presolver cannot decide.

    Expects angle-marked facets of a simple 3-connected sphere and optional
    positive trial lengths as exact real algebraic numbers by sorted edge.
    """
    faces = oriented_faces(facets)
    try:
        seeds = {}
        while True:
            folds = _folds(faces, seeds)
            if not folds:
                return None
            frames, implied = _directions(faces, folds)
            if not implied:
                break
            # A path across positioned faces also determines the dihedral
            # of a free edge between two of those faces. It may close a
            # spherical link that reaches another component.
            seeds = {**folds, **implied}
    except _Impossible as exc:
        return dict(status="excluded", method="convex spherical folds", reason=str(exc))
    if frames is None or edge_lengths is None:
        return None
    steps = defaultdict(dict)
    for i, (ring, _) in enumerate(faces):
        directions = frames[i][1]
        for j, v in enumerate(ring):
            w = ring[(j+1)%len(ring)]
            length = edge_lengths[_edge(v, w)]
            if not REAL.gt(length, 0):
                return None
            steps[v][w] = tuple(x*length for x in directions[v])
    zero = (REAL(0),)*3
    points = {0: zero}
    todo = [0]
    while todo:
        v = todo.pop()
        for w, offset in steps[v].items():
            new = tuple(x+y for x, y in zip(points[v], offset))
            if w in points and new != points[w]:
                return None
            if w not in points:
                points[w] = new
                todo.append(w)
    original = [points[i] for i in range(len(steps))]
    # Choose unit edge when the common metric realizes an equilateral map.
    edge_unit = next(iter(edge_lengths.values()))
    if edge_unit != 1 and all(length == edge_unit for length in edge_lengths.values()):
        original = [tuple(x/edge_unit for x in p) for p in original]
    try:
        checks = _verify(faces, original)
    except ValueError:
        return None
    return dict(status="realized", method="convex spherical folds", coordinate_format="flint-fexpr",
                coordinates=[[exact_expression(x) for x in point] for point in original], checks=checks)
