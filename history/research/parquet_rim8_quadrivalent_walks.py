"""Exhaust the exterior sides of a disk with fixed normals and angular words.

The options are the full spherical-link walks and the full oriented facets
that contain their tangent corners. Equal supporting normals identify one
maximal facet. Equal rays from the same vertex identify one complete edge.
Only forced identifications are made, and an open complement is tested again.
"""
from collections import Counter
from hashlib import sha256
from itertools import product

from parquet_f_cap_witnesses import canonical_map
from parquet_rim365_exhaustion import possible_faces, tangent_sectors
from parquet_rim8_boundary import boundary_chains
from parquet_rim8_fold_walk import exterior_sectors, full_words_possible, matching_cycles
from parquet_rim8_frames import neg, vector_id
from parquet_rim8_lengths import Partition, disk_topology


def _extend(disk, selected, normal_groups):
    """Merge all required corners and edges; retain metric frames on all facets."""
    facets = list(disk)
    next_id = 1 + max(v for ring, *_ in facets for v in ring)
    joins = []
    known_facets = {vector_id(n): (ring, word, dirs) for ring, word, n, dirs in disk}
    for (normal, _), (word, directions, corners) in zip(normal_groups, selected, strict=True):
        key = vector_id(normal)
        if key in known_facets:
            ring, old_word, old_dirs = known_facets[key]
            if len(word) != len(old_word) or directions[0] not in old_dirs:
                return 'conflict', None
            k = old_dirs.index(directions[0])
            if old_word[k:] + old_word[:k] != word or old_dirs[k:] + old_dirs[:k] != directions:
                return 'conflict', None
            ring = ring[k:] + ring[:k]
        else:
            ring = tuple(range(next_id, next_id + len(word)))
            next_id += len(word)
            facets.append((ring, word, normal, directions))
        joins.extend((ring[j], v) for j, v in corners)
    vertices = Partition(next_id)
    for a, b in joins:
        vertices.join(a, b)
    edges = [
        (a, b, vector_id(d), vector_id(neg(d)))
        for ring, _, _, directions in facets
        for a, b, d in zip(ring, ring[1:] + ring[:1], directions)
    ]
    changed = True
    while changed:
        seen = {}
        changed = False
        for a, b, forward, back in edges:
            for start, end, d in ((a, b, forward), (b, a, back)):
                changed |= vertices.join(end, seen.setdefault((vertices.root(start), d), end))
    result = [(tuple(vertices.root(v) for v in ring), w, n, ds) for ring, w, n, ds in facets]
    oriented = {}
    for a, b, d, opposite in edges:
        a, b = vertices.root(a), vertices.root(b)
        if a == b or (a, b) in oriented or ((b, a) in oriented and oriented[b, a] != opposite):
            return 'conflict', None
        oriented[a, b] = d
    face_sets = []
    for ring, *_ in result:
        if len(set(ring)) != len(ring):
            return 'conflict', None
        sides = {frozenset((a, b)) for a, b in zip(ring, ring[1:] + ring[:1])}
        for vs, other_sides in face_sets:
            common = vs.intersection(ring)
            if len(common) > 1 and (common not in sides or common not in other_sides):
                return 'conflict', None
        face_sets.append((frozenset(ring), sides))
    if all((b, a) in oriented for a, b in oriented):
        if len({a for a, b in oriented}) - len(oriented) // 2 + len(result) != 2:
            return 'conflict', None
        return 'closed', result
    if not disk_topology([ring for ring, *_ in result]):
        return 'non_disk_boundary', result
    return 'open', result


def closure_layers(disk):
    """Yield (status, facets, statistics) for a single exhaustive outer layer."""
    _, boundary = boundary_chains(disk)
    counts = Counter()
    counts['boundary_edges'] = len(boundary)
    for walk in matching_cycles(boundary):
        counts['fold_and_edge_walks'] += 1
        if not full_words_possible(walk):
            continue
        counts['whole_word_walks'] += 1
        sectors = [exterior_sectors(v, opt) for v, opt in zip(boundary, walk, strict=True)]
        for selected_sectors in product(*sectors):
            counts['full_link_choices'] += 1
            if any(not 1 <= len(s) <= 3 for s in selected_sectors):
                raise ValueError('Unresolved rim vertex with zero or more than three exterior sectors')
            groups = tangent_sectors(disk, walk, selected_sectors)
            faces = [possible_faces(n, corners) for n, corners in groups]
            for selected in product(*faces):
                status, added = _extend(disk, selected, groups)
                counts['full_facet_assignments'] += 1
                counts[status] += 1
                if added is not None:
                    yield status, added, None
    yield 'statistics', None, dict(counts)


def close_disk(disk, *, closed_maps=None):
    """Recursively extend forced disks and record each resulting unmarked map.

    closed_maps may be a shared dictionary from digest to framed closed map.
    Coordinates or separate constructions can then test all surviving maps.
    A boundary outside the implemented walker remains explicit in the record.
    """
    digests = set()
    layers, unresolved = [], []

    def advance(current, depth):
        try:
            for status, facets, counts in closure_layers(current):
                if status == 'statistics':
                    layers.append({'depth': depth, **counts})
                elif status == 'closed':
                    code = canonical_map([(ring, word) for ring, word, _, _ in facets])
                    digest = sha256(repr(code).encode()).hexdigest()
                    digests.add(digest)
                    if closed_maps is not None:
                        existing = closed_maps.setdefault(digest, facets)
                        if existing is not facets:
                            assert canonical_map([(ring, w) for ring, w, _, _ in existing]) == code
                elif status == 'open':
                    if len(facets) <= len(current):
                        raise ValueError('The complement has an open boundary after reusing only old facets')
                    advance(facets, depth + 1)
                else:
                    unresolved.append({'depth': depth, 'reason': status})
        except ValueError as error:
            unresolved.append({'depth': depth, 'reason': str(error)})

    advance(disk, 1)
    return {'layers': layers, 'closed_maps': sorted(digests), 'unresolved_boundaries': unresolved}
