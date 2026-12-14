"""Bevel subsets of a truncated cube, with every marked trivalent rim read back."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

from parquet_f_cap_witnesses import canonical_map
from parquet_rim8_control_closures import read_mark
from parquet_rim8_cupola import octagonal_arcs, seed_facets
from parquet_rim8_frames import vector_id
from parquet_sixty_ncap_witnesses import bevel, certify_case, parent_model


def octagonal_markings(faces, arcs):
    """Read every B with this belt, including any quadrivalent outer rim.

    A B elsewhere on the same polyhedron can have a different belt. Test
    the five incident stars before following the octagonal rim from that B.
    """
    degrees = Counter(v for ring,_ in faces for v in ring)
    uses = defaultdict(list)
    for i,(ring,_) in enumerate(faces):
        for a,b in zip(ring,ring[1:]+ring[:1]):
            uses[frozenset((a,b))].append(i)
    for seed in seed_facets(faces):
        ring, word = faces[seed]
        if any(degrees[v] != 3 for v in ring):
            continue
        start = word.index(3)
        ring = ring[start:] + ring[:start]
        sizes = []
        for a,b in zip(ring,ring[1:]+ring[:1]):
            other, = (i for i in uses[frozenset((a,b))] if i != seed)
            sizes.append(faces[other][1])
        if sizes != [(k,)*k for k in (8,4,8,4,8)]:
            continue
        views = [read_mark(faces, seed, reflected) for reflected in (False,True)]
        canonical = min(view[0] for view in views)
        rim = tuple(arcs.index(p)+1 for p in canonical)
        words = {tuple(w for _,w in intervals) for paths,intervals,_ in views if paths == canonical}
        yield seed, rim, words


def restored_cube_map(facets):
    """Return the full unmarked map after opening the hidden axial rectangles.

    At each of their fourfold corners the unnormalized support normals satisfy
    axis + body diagonal = first bevel + second bevel. Moving the axial facet
    a small distance inward creates an edge shared with the diagonal facet.
    """
    supports, at_vertex, across_edge = [], defaultdict(list), defaultdict(set)
    for i,(ring,_,normal,_) in enumerate(facets):
        magnitude = next(abs(x) for x in normal if x != 0)
        sign = tuple(0 if x == 0 else 1 if x == magnitude else -1 for x in normal)
        assert all(x == s*magnitude for x,s in zip(normal,sign))
        supports.append(sign)
        for v,w in zip(ring,ring[1:]+ring[:1]):
            at_vertex[v].append(i)
            across_edge[frozenset((v,w))].add(i)
    directions = [sum(s != 0 for s in normal) for normal in supports]
    fourfold = {v for v,star in at_vertex.items() if len(star) == 4}
    assert all(3 <= len(star) <= 4 for star in at_vertex.values())
    for v in fourfold:
        axis, first, second, diagonal = sorted(at_vertex[v], key=directions.__getitem__)
        assert [directions[i] for i in (axis,first,second,diagonal)] == [1,2,2,3]
        assert all(a+d == b+c for a,b,c,d in zip(supports[axis],supports[first],
                                                  supports[second],supports[diagonal]))
        ring, word = facets[axis][:2]
        assert word == (4,)*4 and fourfold.issuperset(ring)

    vertex_ids, restored = {}, []
    for i,(ring,word,_,_) in enumerate(facets):
        polygon, labels = [], []
        for j,(v,k) in enumerate(zip(ring,word)):
            if v not in fourfold:
                corners = [((v,None), k)]
            elif directions[i] == 2:
                corners = [((v,i), k)]
            else:
                assert (directions[i],k) in ((1,4),(3,3))
                label = 8 if k == 4 else 6
                corners = []
                for neighbor in (ring[j-1],ring[(j+1) % len(ring)]):
                    bevel_face, = across_edge[frozenset((v,neighbor))] - {i}
                    assert directions[bevel_face] == 2
                    corners.append(((v,bevel_face),label))
            for key,angle in corners:
                polygon.append(vertex_ids.setdefault(key, len(vertex_ids)))
                labels.append(angle)
        restored.append((polygon,tuple(labels)))
    return canonical_map(restored)


def edge_subset_orbits(points, faces):
    """Use the 48 signed coordinate permutations on the twelve old cube edges."""
    uses = Counter()
    triangles = []
    for ring, word in faces:
        if word == (3,)*3:
            triangles.append(set(ring))
        else:
            assert word == (8,)*8
            uses.update(tuple(sorted((a,b))) for a,b in zip(ring,ring[1:]+ring[:1]))
    edges = sorted(e for e,count in uses.items() if count == 2)
    assert len(edges) == 12
    ids = {vector_id(p):i for i,p in enumerate(points)}
    group = set()
    for axes in permutations(range(3)):
        for signs in product((-1,1), repeat=3):
            image = [ids[vector_id(tuple(s*p[i] for s,i in zip(signs,axes)))] for p in points]
            group.add(tuple(edges.index(tuple(sorted((image[a],image[b])))) for a,b in edges))
    assert len(group) == 48
    used = set()
    for size in range(2,len(edges)+1):
        for selection in combinations(range(len(edges)),size):
            if selection in used:
                continue
            ends = {v for j in selection for v in edges[j]}
            if not any(len(t & ends) == 2 for t in triangles):
                continue
            orbit = {tuple(sorted(g[j] for j in selection)) for g in group}
            used.update(orbit)
            yield tuple(edges[j] for j in selection), len(orbit)
    assert len(used) == 3921


def witness_catalogue(arcs=None, *, canonical_codes=None):
    """Return unmarked cube witnesses and the full assignments of their markings."""
    if arcs is None:
        arcs = octagonal_arcs()
    parent, panels, _ = parent_model(8)
    models, assignments = {}, defaultdict(set)
    for edges, size in edge_subset_orbits(parent, panels):
        points, faces = bevel(parent, panels, edges)
        cert = certify_case(8, points, faces)
        code = cert["unmarked_map_sha256"]
        assert code not in models
        if canonical_codes is not None:
            canonical_codes[code] = canonical_map(faces)
        degrees = Counter(v for ring, _ in faces for v in ring)
        assert set(degrees.values()) == {3}
        rims = set()
        marked = seed_facets(faces)
        markings = list(octagonal_markings(faces, arcs))
        assert [seed for seed,_,_ in markings] == marked
        for seed,rim,words in markings:
            rims.add(rim)
            for selection in words:
                assignments[rim, selection].add(code)
        assert rims
        models[code] = {"family":"cube", "VEF":cert["VEF"], "vertex_degrees":{3:len(degrees)},
                        "selected_edges":edges, "indexed_subsets_in_orbit":size,
                        "rims":sorted(rims), "marked_seed_facets":marked}
    assert len(models) == 127
    assert len({rim for rim,_ in assignments}) == 36
    return models, dict(assignments)
