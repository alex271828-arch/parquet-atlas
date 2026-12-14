"""Enumerate whole faces on a free-ended strip of an n=8 or n=10 panel."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product

from parquet_layer_links import dot, known_rays
from parquet_mixed_chains import REAL, trig
from parquet_octagon_rim import RimVertex, finite_menu
from parquet_rim8_incidence import reverse_arc
from parquet_rim8_layer_links import (
    closed_fan, compatible, entering_fails, exposed_chain, has_link, spoke_pairs, word_domains,
)


def reflected_assignment(edges, corners):
    """Reflect the strip, keeping each edge word rooted at its new first endpoint."""
    return (tuple((w[1], w[0]) + w[:1:-1] for w in reversed(edges)),
            tuple(w[:1] + w[:0:-1] for w in reversed(corners)))


@cache
def adjacent_folds(left, right):
    if closed_fan(left) or closed_fan(right):
        # Such a seam is already full. Its two projected rays are the
        # same geometric edge. Leave any further identifications to gluing.
        return True
    first, second = finite_menu(left), finite_menu(right)
    return first is None or second is None or compatible(first, second)


@cache
def entered_fold(left, right):
    if closed_fan(left) or closed_fan(right):
        return True
    menu = finite_menu(left)
    return menu is None or not entering_fails(menu, right)


def strip_vertices(n, path, edges, corners):
    return tuple(exposed_chain(edges, corners, spoke_pairs(path, n)))


def reverse_vertices(vertices):
    return tuple(RimVertex(v.labels[::-1], v.folds[::-1]) for v in reversed(vertices))


@cache
def strip_census(n, path):
    """Return cumulative stage counts and every surviving rooted (edges,corners).

    The first and last octagon/decagon spokes remain free. Match folds only
    on edges whose two endpoint fans belong to the exposed interior chain.
    Individual spherical links and transfers use exact algebraic cosines.
    """
    if len(path) != n-4:
        raise ValueError("Expected the complete sequence of n-4 free vertices")
    edges_domain, corners_domain = word_domains(path)
    counts = Counter()
    survivors = []
    for edges in product(*edges_domain):
        for corners in product(*corners_domain):
            counts["assignments"] += 1
            vertices = strip_vertices(n, path, edges, corners)
            if not all(has_link(v) for v in vertices):
                continue
            counts["all_outer_links"] += 1
            if not all(adjacent_folds(u, v) for u,v in zip(vertices, vertices[1:])):
                continue
            counts["neighboring_finite_menus"] += 1
            if not all(entered_fold(u, v) for chain in (vertices, reverse_vertices(vertices))
                       for u,v in zip(chain, chain[1:])):
                continue
            survivors.append((edges,corners))
    return ({"assignments":counts["assignments"], "all_outer_links":counts["all_outer_links"],
             "neighboring_finite_menus":counts["neighboring_finite_menus"],
             "survive":len(survivors)}, tuple(survivors))


def verify_reflection(n, path):
    """Compare full oriented results, including asymmetric assignments on a fixed path."""
    other = reverse_arc(path)
    counts, assignments = strip_census(n, path)
    reverse_counts, reflected = strip_census(n, other)
    assert counts == reverse_counts
    assert {reflected_assignment(e,c) for e,c in assignments} == set(reflected)
    for edges,corners in assignments:
        pair = reflected_assignment(edges, corners)
        assert reflected_assignment(*pair) == (edges, corners)
        assert strip_vertices(n, other, *pair) == reverse_vertices(strip_vertices(n,path,edges,corners))


def adjacent_quadrivalent_gaps():
    """Exact gap obstructions at the common edge of two consecutive Q blocks."""
    u = ((3,10),(10,3))
    d = ((6,4),(4,6))
    q = ((3,4,3),)*2
    square = (4,)*4
    root = REAL(5).sqrt()
    tests = [((3,3,3), (4,3,4), -3*(1+root)/20, (5,6)),
             ((3,3,6,6), (4,6), -(15+root)/20, (11,12))]
    for blocks in product((u,d,q), repeat=3):
        for j,(left,right) in enumerate(zip(blocks,blocks[1:])):
            if left != q or right != q:
                continue
            i = 2*j+1
            spokes = spoke_pairs(sum(blocks, ()),10)[i:i+2]
            for word,labels,value,(lower,upper) in tests:
                fan = exposed_chain((word,), (square,square), spokes)[1]
                rays = known_rays(fan.labels, fan.folds)
                assert fan.labels == labels and dot(rays[0],rays[-1]) == value
                assert REAL.lt(trig(upper,True)[0],value) and REAL.lt(value,trig(lower,True)[0])
    return [{"edge_word":word, "outer_fan":labels, "gap_cosine":repr(value),
             "gap_strictly_between_labels":bounds} for word,labels,value,bounds in tests]


def shallow_bevel_controls():
    """Read all 32 local no-cupola controls from a beveled truncated dodecahedron.

    Three bits select old edges along the far side of one original pentagon.
    Two more select the off-panel edges at its intervening corners. All
    other edges retain their original state, including the two seed bevels.
    Returns the oriented path -> set of rooted (edges,corners) assignments.
    """
    from parquet_rim8_control_closures import read_face
    from parquet_sixty_ncap_witnesses import bevel, parent_model, platonic

    points, parent_faces, seed_cuts = parent_model(10)
    _, graph, polygons = platonic(10)
    polygon = next(p for p in polygons if p[0] == 0)
    _, a, b, c, d = polygon
    far_b, = graph[b] - set(polygon)
    far_c, = graph[c] - set(polygon)
    panel = len(graph) + polygons.index(polygon)

    def remnant(v, w):
        return (parent_faces[v][0][sorted(graph[v]).index(w)],
                parent_faces[w][0][sorted(graph[w]).index(v)])

    choices = [remnant(v,w) for v,w in ((a,b),(b,c),(c,d),(b,far_b),(c,far_c))]
    controls = defaultdict(set)
    for mask in product((False,True), repeat=5):
        selected = seed_cuts + [edge for edge,cut in zip(choices,mask) if cut]
        _, faces = bevel(points, parent_faces, selected)
        seed_ring = faces[0][0]
        decagon = set(faces[panel][0])
        start, = ((v,w) for v,w in zip(seed_ring,seed_ring[1:]+seed_ring[:1])
                  if v in decagon and w in decagon)
        ring, _ = read_face(faces[panel], *reversed(start))
        edge_words = []
        for j in range(2,9):
            v, w = ring[j:j+2]
            other, = (face for i,face in enumerate(faces)
                      if i != panel and v in face[0] and w in face[0])
            edge_words.append(read_face(other,v,w)[1])
        path = tuple((left[1], right[0]) for left,right in zip(edge_words,edge_words[1:]))
        controls[path].add((tuple(edge_words[1:-1]), ((),)*6))
    assert len(controls) == 8 and all(len(rows) == 4 for rows in controls.values())
    return dict(controls)
