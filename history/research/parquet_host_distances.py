"""Exact convex realization or obstructions from distances within the facets.

At a fixed positive metric, a new point at known distances to three
noncollinear placed points has at most two positions. We test both. A positive
metric solving all facial closures suffices for exclusion: in a hypothetical
realization, rescale its oriented edge vectors to those lengths. The face
boundaries close and integrate on the sphere. For each old supporting normal,
every vertex outside the facet still has a strictly height-increasing edge
path to it. Thus the rescaled polyhedron has exactly the same maximal facets.
A surviving partial placement without a third anchor is always undecided.
"""

from itertools import combinations

from parquet_f_cap_witnesses import add, scale, sub
from parquet_layer_links import cross, dot
from parquet_mixed_chains import REAL, trig
from parquet_rim10_realization import echelon, exact_expression
from parquet_side_lengths import closure_matrix
from parquet_sixty_q27_exact_read import read_exact


METHOD = "exact facet distances"
LABEL = {60: 3, 90: 4, 108: 5, 120: 6}
ZERO, ONE = REAL(0), REAL(1)


def pair(v, w):
    return (v, w) if v < w else (w, v)


def face_edges(ring):
    return [pair(v, ring[(i+1) % len(ring)]) for i, v in enumerate(ring)]


def distance2(p, q):
    a = sub(p, q)
    return dot(a, a)


def flat_face(ring, angles, lengths):
    points = {}
    x, y, c, s = ZERO, ZERO, ONE, ZERO
    for i, v in enumerate(ring):
        j = (i+1) % len(ring)
        points[v] = (x, y, ZERO)
        length = lengths[pair(v, ring[j])]
        x, y = x+length*c, y+length*s
        interior_cos, turn_sine = trig(LABEL[angles[j]], True)
        c, s = -c*interior_cos-s*turn_sine, c*turn_sine-s*interior_cos
    if x != 0 or y != 0:
        raise ValueError("input metric fails planar face closure")
    return points


def edge_classes(facets, lengths):
    """Compare normalized linear forms on the exact face-closure nullspace."""
    system = [list(zip(face_edges(ring), (LABEL[a] for a in word))) for ring, word in facets]
    edges, rows = closure_matrix(system)
    pivots = echelon({i: x for i, x in enumerate(row) if x != 0} for row in rows)
    free = [i for i in range(len(edges)) if i not in pivots]
    forms = {j: [ONE if i == j else ZERO for i in free] for j in free}
    for j, tail in sorted(pivots.items(), reverse=True):
        forms[j] = [-sum((value * forms[k][i] for k, value in tail.items()), ZERO)
                    for i in range(len(free))]
    classes = []
    for i, edge in enumerate(edges):
        signature = tuple(x/lengths[edge] for x in forms[i])
        for known, group in classes:
            if signature == known:
                group.add(edge)
                break
        else:
            classes.append((signature, {edge}))
    return [group for _, group in classes]


def consistent(facets, points):
    """Every test is necessary also on an incomplete set of coordinates."""
    if any(distance2(a, b) == 0 for a, b in combinations(points.values(), 2)):
        return False
    for ring, word in facets:
        placed = [v for v in ring if v in points]
        for i, v in enumerate(ring):
            a, b = ring[i-1], ring[(i+1) % len(ring)]
            if a not in points or v not in points or b not in points:
                continue
            left, right = sub(points[a], points[v]), sub(points[b], points[v])
            prod = dot(left, right)
            cosine = trig(LABEL[word[i]], True)[0]
            if REAL.cmp(prod, 0) != REAL.cmp(cosine, 0) or (
                    prod*prod != cosine*cosine*dot(left, left)*dot(right, right)):
                return False
        if len(placed) < 3:
            continue
        base = points[placed[0]]
        normal = cross(sub(points[placed[1]], base), sub(points[placed[2]], base))
        if dot(normal, normal) == 0:
            return False
        if any(dot(normal, sub(points[v], base)) != 0 for v in placed[3:]):
            return False
        # The first three lie in their prescribed cyclic order.
        for i, v in enumerate(placed):
            edge = sub(points[placed[(i+1) % len(placed)]], points[v])
            for w in placed:
                if w not in (v, placed[(i+1) % len(placed)]):
                    if not REAL.gt(dot(normal, cross(edge, sub(points[w], points[v]))), 0):
                        return False
        side = None
        for w, p in points.items():
            if w not in ring:
                sign = REAL.cmp(dot(normal, sub(p, base)), 0)
                if sign == 0 or (side is not None and sign != side):
                    return False
                side = sign
    return True


def two_positions(a, b, c, ra, rb, rc):
    """Intersections of three spheres with noncollinear centers."""
    u, v = sub(b, a), sub(c, a)
    normal = cross(u, v)
    det = dot(normal, normal)
    uu, uv, vv = dot(u, u), dot(u, v), dot(v, v)
    x, y = (ra - rb + uu)/2, (ra - rc + vv)/2
    along = add(scale(u, (x*vv-y*uv)/det), scale(v, (y*uu-x*uv)/det))
    h2 = (ra-dot(along, along))/det
    if REAL.lt(h2, 0):
        return ()
    base = add(a, along)
    if h2 == 0:
        return (base,)
    delta = scale(normal, REAL.sqrt(h2))
    return add(base, delta), sub(base, delta)


def search_metric(facets, lengths, group):
    """Return (points, excluded) for this scale-normalized set of distances."""
    vertices = {v for ring, _ in facets for v in ring}
    squares = {e: lengths[e]**2 for e in group}
    roots = []
    for ring, word in facets:
        if set(face_edges(ring)) <= group:
            local = flat_face(ring, word, lengths)
            roots.append(local)
            for v, w in combinations(ring, 2):
                squares[pair(v, w)] = distance2(local[v], local[w])
    if not roots:
        return None, False

    def search(points):
        if not consistent(facets, points):
            return None, True
        if len(points) == len(vertices):
            return dict(points), False
        choices = sorted(((v, [w for w in points if pair(v, w) in squares])
                          for v in sorted(vertices - points.keys())), key=lambda x: -len(x[1]))
        for v, neighbors in choices:
            for a, b, c in combinations(neighbors, 3):
                ab, ac = sub(points[b], points[a]), sub(points[c], points[a])
                normal = cross(ab, ac)
                if dot(normal, normal) == 0:
                    continue
                possible = two_positions(points[a], points[b], points[c],
                                         *(squares[pair(v, w)] for w in (a,b,c)))
                all_excluded = True
                for p in possible:
                    if any(distance2(p, points[w]) != squares[pair(v, w)] for w in neighbors):
                        continue
                    points[v] = p
                    witness, excluded = search(points)
                    del points[v]
                    if witness is not None:
                        return witness, False
                    all_excluded &= excluded
                return None, all_excluded
        return None, False

    for base in sorted(roots, key=len, reverse=True):
        witness, excluded = search(dict(base))
        if witness is not None or excluded:
            return witness, excluded
    return None, False


def resolve_distances(facets, edge_lengths):
    # This exact shortcut is intended for small cores ahead of the general
    # decision procedure. It has exponential reflection branching in general.
    if len({v for ring, _ in facets for v in ring}) > 12:
        return None

    def positive(points):
        return dict(status="realized", method=METHOD,
                    coordinate_format="flint-fexpr",
                    coordinates={str(v): [exact_expression(x) for x in p] for v, p in sorted(points.items())})

    all_edges = set(edge_lengths)
    witness, all_excluded = search_metric(facets, edge_lengths, all_edges)
    if witness is not None:
        return positive(witness)
    if all_excluded:
        return dict(status="excluded", method=METHOD,
                    reason="Every trilateration at a positive face-closing metric fails strict realization.")
    for group in edge_classes(facets, edge_lengths):
        if group == all_edges:
            continue
        witness, excluded = search_metric(facets, edge_lengths, group)
        if witness is not None:
            return positive(witness)
        if excluded:
            return dict(status="excluded", method=METHOD, proportional_edges=sorted(group),
                        reason="All trilaterations of the scale-forced distances violate the angular map or strict support.")
    return None


def verify_distance_geometry(facets, geometry):
    if geometry.get("method") != METHOD or geometry.get("status") != "realized":
        return False
    try:
        points = {int(v): tuple(read_exact(x) for x in p) for v, p in geometry["coordinates"].items()}
        return (set(points) == {v for ring, _ in facets for v in ring}
                and all(len(p) == 3 for p in points.values()) and consistent(facets, points))
    except (KeyError, ValueError, TypeError, ArithmeticError):
        return False
