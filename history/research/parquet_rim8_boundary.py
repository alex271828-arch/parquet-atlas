"""Read the ordered sector chains on the boundary of a glued octagonal disk."""
from collections import defaultdict

from parquet_layer_links import dot, fold_id
from parquet_octagon_rim import RimVertex
from parquet_rim8_frames import edge_directions, neg, vector_id
from parquet_rim8_lengths import Partition


def oriented_disk(model, frames, *, join_coincident_rays):
    """Return distinct facets as (vertex ring, angle word, normal, directions).

    A facet with a given outward normal is unique in a convex polyhedron.
    For the supplied disk the intrinsic seam identifications already equate
    all copies. Equal directed rays at the same vertex must also represent
    the same complete edge of the polyhedron. Joining these edges removes
    spurs from the exposed boundary when a star is already full.
    """
    entries, _ = model
    by_normal, occurrences, facets = {}, defaultdict(list), []
    nvertices = 0
    for face, frame in zip(entries, frames, strict=True):
        edges, word = zip(*face)
        dirs = edge_directions(frame, word)
        normal = vector_id(frame[0])
        start = edges.index(min(edges))
        ordered = tuple((edges[j], word[j], vector_id(dirs[j]))
                        for j in range(len(edges)))
        signature = ordered[start:] + ordered[:start]
        if normal in by_normal:
            if by_normal[normal] != signature:
                raise ValueError("Coincident supporting facets require further identifications")
            continue
        by_normal[normal] = signature
        ring = tuple(range(nvertices, nvertices+len(face)))
        nvertices += len(face)
        facets.append((ring, word, frame[0], dirs))
        for j, e in enumerate(edges):
            occurrences[e].append((ring[j], ring[(j+1) % len(ring)], dirs[j]))
    vertices = Partition(nvertices)
    for sides in occurrences.values():
        assert len(sides) in (1, 2)
        if len(sides) == 2:
            (a,b,d), (c,e,f) = sides
            assert d == neg(f)
            vertices.join(a,e)
            vertices.join(b,c)
    if join_coincident_rays:
        while True:
            rays = {}
            changed = False
            for ring, _, _, dirs in facets:
                for a,b,d in zip(ring, ring[1:]+ring[:1], dirs):
                    for v,w,r in ((a,b,d), (b,a,neg(d))):
                        key = vertices.root(v), vector_id(r)
                        other = rays.setdefault(key,w)
                        changed |= vertices.join(w,other)
            if not changed:
                break
    return [(tuple(vertices.root(v) for v in ring), word, n, ds)
            for ring,word,n,ds in facets]


def boundary_chains(facets):
    """Walk the boundary, going from the incoming sector to the outgoing one."""
    sectors = defaultdict(dict)
    for i, (ring, word, _, _) in enumerate(facets):
        assert len(set(ring)) == len(ring)
        for j, (v,a) in enumerate(zip(ring,word)):
            prev, nxt = ring[j-1], ring[(j+1) % len(ring)]
            assert prev not in sectors[v]
            sectors[v][prev] = (nxt, i, a)
    chains, following = {}, {}
    for v, fan in sectors.items():
        incoming = fan.keys() - {s[0] for s in fan.values()}
        if not incoming:
            continue
        p, = incoming
        labels, normals = [], []
        while p in fan:
            p,i,a = fan[p]
            labels.append(a)
            normals.append(facets[i][2])
        assert len(labels) == len(fan)
        folds = tuple(fold_id(-dot(a,b)) for a,b in zip(normals,normals[1:]))
        chains[v] = RimVertex(tuple(labels),folds)
        following[v] = p
    first = min(chains)
    cycle, v = [], first
    while v not in cycle:
        cycle.append(v)
        v = following[v]
    assert v == first and len(cycle) == len(chains)
    return tuple(cycle), tuple(chains[v] for v in cycle)
