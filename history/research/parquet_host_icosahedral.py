"""Exact, archive-independent PP realizations from parallel cuts of an icosahedron.

Coordinates use integer numerators in Z[sqrt(5)] and one common positive
denominator per polyhedron. The vertices of every equilateral realization
are scaled to unit edge. Facet angles in output records are in degrees.
"""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd, isqrt

import networkx as nx

from parquet_core_triangulation_icosahedron import (
    EMBEDDING, GRAPH, VERTICES, cut_orbits, develop, old_edge_end,
)


def _sub(x, y):
    return x[0] - y[0], x[1] - y[1]


def _mul(x, y):
    a, b = x
    c, d = y
    return a*c + 5*b*d, a*d + b*c


def _sign(x):
    a, b = x
    if a == 0 or b == 0 or (a > 0) == (b > 0):
        return (a + b > 0) - (a + b < 0)
    value = a*a - 5*b*b
    return ((value > 0) - (value < 0)) * (1 if a > 0 else -1)


def _difference(x, y):
    return tuple(_sub(a, b) for a, b in zip(x, y))


def _dot(x, y):
    terms = [_mul(a, b) for a, b in zip(x, y)]
    return sum(t[0] for t in terms), sum(t[1] for t in terms)


def _cross(x, y):
    return tuple(_sub(_mul(x[i], y[j]), _mul(x[j], y[i])) for i, j in ((1, 2), (2, 0), (0, 1)))


def _check_angle(x, y, degrees):
    dot = _dot(x, y)
    squared = _mul(dot, dot)
    lengths = _mul(_dot(x, x), _dot(y, y))
    if _sign(lengths) <= 0:
        return False
    if degrees == 90:
        return dot == (0, 0)
    if degrees in (60, 120):
        return _sign(dot) == (1 if degrees == 60 else -1) and _mul((4, 0), squared) == lengths
    if degrees == 108:
        return _sign(dot) < 0 and _mul((8, 0), squared) == _mul((3, -1), lengths)
    return False


def verify_certificate(record):
    """Recheck the convex hull, every face angle, and sphere incidence exactly.

    Raises ValueError on a failed certificate; accepts either native or
    JSON-decoded coordinate lists. The facet cycles must point outwards.
    """
    data = record["geometry"]
    if data["field"] != "Q(sqrt(5))" or not isinstance(data["denominator"], int) or data["denominator"] <= 0:
        raise ValueError("Invalid coordinate field or denominator")
    coords = [tuple(tuple(x) for x in p) for p in data["coordinates"]]
    if any(len(p) != 3 or any(len(q) != 2 or any(type(v) is not int for v in q) for q in p) for p in coords):
        raise ValueError("Coordinates need integer coefficient pairs")
    if len(set(coords)) != len(coords) or len(coords) < 4:
        raise ValueError("Repeated or insufficient vertices")
    darts = Counter()
    used_vertices = set()
    used_faces = set()
    supports = 0
    faces = record["facets"]
    for ring, angles in faces:
        vertices = frozenset(ring)
        if len(vertices) != len(ring) or vertices in used_faces or not vertices <= set(range(len(coords))):
            raise ValueError("Invalid facet cycle")
        angle_multiset = tuple(sorted(angles))
        if len(ring) != len(angles) or angle_multiset not in {
                (60, 60, 60), (60, 60, 120, 120), (90,)*4, (108,)*5}:
            raise ValueError("Facet outside five-face alphabet")
        used_vertices.update(vertices)
        used_faces.add(vertices)
        p, q, r = (coords[i] for i in ring[:3])
        normal = _cross(_difference(q, p), _difference(r, p))
        for j, point in enumerate(coords):
            side = _sign(_dot(normal, _difference(point, p)))
            if side != (0 if j in vertices else -1):
                raise ValueError("Facet plane incidences or strict support failed")
            if j not in vertices:
                supports += 1
        for i, v in enumerate(ring):
            u, w = ring[i-1], ring[(i+1) % len(ring)]
            before = _difference(coords[u], coords[v])
            after = _difference(coords[w], coords[v])
            if not _check_angle(before, after, angles[i]):
                raise ValueError("Incorrect corner angle")
            # Every other vertex of this facet must be strictly left of v->w.
            for b in vertices - {v, w}:
                turn = _dot(normal, _cross(after, _difference(coords[b], coords[v])))
                if _sign(turn) <= 0:
                    raise ValueError("Nonconvex or incorrectly ordered facet")
            darts[v, w] += 1
    if used_vertices != set(range(len(coords))):
        raise ValueError("Unreferenced point")
    if any(n != 1 or darts[w, v] != 1 for (v, w), n in darts.items()):
        raise ValueError("Facet cycles do not form a closed oriented surface")
    if len(coords) - len(darts)//2 + len(faces) != 2:
        raise ValueError("Euler characteristic is not two")
    return dict(corner_angles=len(darts), strict_vertex_facet_supports=supports)


def _reference_vertices():
    # Coordinates are numerators for the standard unit-edge icosahedron,
    # with denominator 4. Construct the label correspondence from distances.
    vertices = []
    for a, b in product((-1, 1), repeat=2):
        p = ((0, 0), (2*a, 0), (b, b))
        vertices.extend(p[i:] + p[:i] for i in range(3))
    graph = nx.Graph()
    graph.add_nodes_from(range(len(vertices)))
    for i, j in combinations(graph, 2):
        delta = _difference(vertices[i], vertices[j])
        if _dot(delta, delta) == (16, 0):
            graph.add_edge(i, j)
    correspondence = next(nx.isomorphism.GraphMatcher(GRAPH, graph).isomorphisms_iter())
    return [vertices[correspondence[i]] for i in VERTICES]


def _record(labels, reference, setbacks, midpoint):
    blocks = defaultdict(list)
    coordinates = {}
    site_types = ["V"]*12
    distances = [0]*12
    for i, distance in enumerate(setbacks):
        site = labels[i]
        distances[site] = distance
        if not distance:
            key = ("old", i)
            blocks[key].append((site, 0))
            coordinates[key] = tuple((6*a, 6*b) for a, b in reference[i])
            continue
        site_types[site] = "P"
        for slot, j in enumerate(EMBEDDING.neighbors_cw_order(i)):
            key = old_edge_end(i, j, setbacks)
            blocks[key].append((site, slot))
            point = tuple(((6-distance)*a + distance*c, (6-distance)*b + distance*d)
                          for (a, b), (c, d) in zip(reference[i], reference[j]))
            if key in coordinates and coordinates[key] != point:
                raise ValueError("Inconsistent shared corner")
            coordinates[key] = point

    keys = sorted(coordinates)
    numbers = {key: i for i, key in enumerate(keys)}
    coords = [coordinates[k] for k in keys]
    facets = []
    length_squares = set()
    degrees = {3: 60, 5: 108, 6: 120}
    for keys_on_face, codes in develop(setbacks):
        ring = [numbers[k] for k in keys_on_face]
        angles = [degrees[c] for c in codes]
        p, q, r = (coords[v] for v in ring[:3])
        if _sign(_dot(_cross(_difference(q, p), _difference(r, p)), p)) < 0:
            ring.reverse()
            angles.reverse()
        for i, v in enumerate(ring):
            delta = _difference(coords[v], coords[ring[i-1]])
            length_squares.add(_dot(delta, delta))
        facets.append((ring, angles))

    denominator = 24
    if len(length_squares) == 1:
        a, b = next(iter(length_squares))
        if b != 0 or isqrt(a)**2 != a or a == 0:
            raise ValueError("Unexpected common edge length")
        denominator = isqrt(a)
    divisor = gcd(denominator, *(v for point in coords for pair in point for v in pair))
    coords = [tuple((a//divisor, b//divisor) for a, b in p) for p in coords]
    record = dict(site_types="".join(site_types), blocks=[sorted(blocks[k]) for k in keys],
                  owners=[min(site for site, _ in blocks[k]) for k in keys], facets=facets,
                  setbacks_in_sixths=distances, midpoint_type=midpoint,
                  geometry=dict(status="realized", method="icosahedral vertex cuts", field="Q(sqrt(5))",
                                denominator=denominator//divisor, coordinates=coords))
    record["geometry"]["checks"] = verify_certificate(record)
    return record


def icosahedral_lifts(graph, *, midpoint_only=True):
    """Yield verified PP types from parallel cuts of the supplied icosahedral host.

    midpoint_only=True exhausts all subsets of midpoint cuts. False exhausts
    the larger simultaneous, parallel vertex-cut family via its contact and
    gap patterns. Other site decorations of the host are outside both scopes.
    """
    if set(graph) != set(range(12)) or graph.number_of_edges() != 30:
        raise ValueError("The vertex-cut construction requires a numbered icosahedral graph")
    maps = nx.isomorphism.GraphMatcher(GRAPH, graph).isomorphisms_iter()
    labels = next(maps, None)
    if labels is None:
        raise ValueError("The supplied host is not isomorphic to the icosahedron")
    reference = _reference_vertices()
    for setbacks, midpoint in cut_orbits(midpoint_only=midpoint_only):
        yield _record(labels, reference, setbacks, midpoint)
