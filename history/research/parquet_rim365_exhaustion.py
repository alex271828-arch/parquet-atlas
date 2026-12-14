"""Complete the facets whose tangent sectors are forced along a matched rim.

The outward normal of a maximal facet determines its identity. Its oriented
side directions and the corner labels observed at the rim constrain its
entire cyclic word. After choosing such a word, coincident rays from a
vertex identify the endpoints of the corresponding complete edges.
"""
from collections import defaultdict
from hashlib import sha256
from itertools import product

from parquet_f_cap_witnesses import canonical_map
from parquet_layer_links import cross, dot, fold_cosine
from parquet_mixed_chains import trig
from parquet_rim8_boundary import boundary_chains
from parquet_rim8_fold_walk import exterior_sectors
from parquet_rim8_frames import combination, edge_directions, neg, neighbor_normal, unit, vector_id
from parquet_rim8_lengths import CATALOGUE, Partition


def corner_ray(ray, normal, label, forward):
    cosine, sine = trig(label, True)
    return combination(cosine, ray, -sine if forward else sine, cross(normal, ray))


def tangent_sectors(disk, walk, sectors=None):
    """Recover every outgoing facet normal and both rays of its known corners."""
    cycle, vertices = boundary_chains(disk)
    halfedges = {
        (a, b): (normal, direction)
        for ring, _, normal, directions in disk
        for a, b, direction in zip(ring, ring[1:] + ring[:1], directions)
    }
    groups = defaultdict(list)
    normals = {}
    for j, (vertex_id, vertex, option) in enumerate(zip(cycle, vertices, walk, strict=True)):
        if sectors is None:
            labels, = exterior_sectors(vertex, option)
        else:
            labels = sectors[j]
        assert 1 <= len(labels) <= 3
        left, incoming = halfedges[cycle[j-1], vertex_id]
        right, outgoing = halfedges[vertex_id, cycle[(j+1) % len(cycle)]]
        # Positive traversal on the exterior facet reverses the boundary edge.
        first = neighbor_normal(right, neg(outgoing), fold_cosine(option[3]))
        last = neighbor_normal(left, neg(incoming), fold_cosine(option[1]))
        next_ray, prev_ray = outgoing, neg(incoming)
        first_end = corner_ray(next_ray, first, labels[0], True)
        last_start = corner_ray(prev_ray, last, labels[-1], False)
        if len(labels) == 1:
            assert first == last and first_end == prev_ray and last_start == next_ray
            parts = [(first, next_ray, prev_ray)]
        elif len(labels) == 2:
            assert first_end == last_start
            parts = [(first, next_ray, first_end), (last, last_start, prev_ray)]
        else:
            assert dot(first_end, last_start) == trig(labels[1], True)[0]
            middle = unit(cross(last_start, first_end))
            parts = [(first, next_ray, first_end), (middle, first_end, last_start),
                     (last, last_start, prev_ray)]
        for label, (normal, start_ray, end_ray) in zip(labels, parts, strict=True):
            key = vector_id(normal)
            normals[key] = normal
            groups[key].append((vertex_id, label, start_ray, end_ray))
    if sectors is None:
        assert not (groups.keys() & {vector_id(n) for _, _, n, _ in disk})
    return [(normals[key], entries) for key, entries in groups.items()]


def possible_faces(normal, corners):
    """Fit every required tangent corner into a full positively oriented word."""
    _, first, _, outgoing = corners[0]
    choices = []
    for word in CATALOGUE.corner_words(first):
        directions = edge_directions((normal, outgoing), word)
        signatures = {
            (label, vector_id(neg(directions[j-1])), vector_id(direction)): j
            for j, (label, direction) in enumerate(zip(word, directions))
        }
        assert len(signatures) == len(word)
        known = []
        for vertex_id, label, start_ray, end_ray in corners:
            signature = label, vector_id(start_ray), vector_id(end_ray)
            if signature not in signatures:
                break
            known.append((signatures[signature], vertex_id))
        else:
            choices.append((word, directions, known))
    return choices


def glue_words(disk, selected):
    """Glue forced corners and complete edges, returning a canonical map if closed."""
    facets = [(list(ring), word, directions) for ring, word, _, directions in disk]
    start = 1 + max(v for ring, _, _ in facets for v in ring)
    known = []
    for word, directions, corners in selected:
        ring = list(range(start, start+len(word)))
        known.extend((ring[j], v) for j, v in corners)
        facets.append((ring, word, directions))
        start += len(word)
    vertices = Partition(start)
    for a, b in known:
        vertices.join(a, b)
    while True:
        seen = {}
        changed = False
        for ring, _, directions in facets:
            for a, b, d in zip(ring, ring[1:]+ring[:1], directions):
                for source, target, ray in ((a, b, d), (b, a, neg(d))):
                    key = vertices.root(source), vector_id(ray)
                    changed |= vertices.join(target, seen.setdefault(key, target))
        if not changed:
            break
    rings = [([vertices.root(v) for v in ring], word) for ring, word, _ in facets]
    if any(len(set(ring)) < len(ring) for ring, _ in rings):
        return "conflict", None
    edges = [(a, b) for ring, _ in rings for a, b in zip(ring, ring[1:]+ring[:1])]
    edge_set = set(edges)
    if len(edge_set) != len(edges):
        return "conflict", None
    if not all((b, a) in edge_set for a, b in edges):
        return "open", None
    assert len({a for a, b in edges}) - len(edges)//2 + len(facets) == 2
    return "closed", canonical_map(rings)


def saturation(disk, walk, witness_faces=None):
    """Enumerate possible remaining facets and compare closed maps with a witness.

    Corners specify both tangent rays. Each maximal facet normal supports a
    single polygon, and each oriented side direction occurs exactly once in a
    strictly convex polygon. Paired sides on every complete facet exhaust the
    connected boundary of any realization.
    """
    groups = tangent_sectors(disk, walk)
    menus = [possible_faces(normal, corners) for normal, corners in groups]
    assert all(menus)
    expected = canonical_map(witness_faces) if witness_faces is not None else None
    result = []
    for selected in product(*menus):
        status, code = glue_words(disk, selected)
        digest = None
        if code is not None:
            if expected is not None:
                assert code == expected
            digest = sha256(repr(code).encode()).hexdigest()
        result.append((status, digest))
    return {"exterior_face_menu_sizes": [len(m) for m in menus],
            "exterior_face_corner_counts": [len(corners) for _, corners in groups],
            "exterior_face_word_choices": [[word for word, _, _ in menu] for menu in menus],
            "labelled_maps": result}
