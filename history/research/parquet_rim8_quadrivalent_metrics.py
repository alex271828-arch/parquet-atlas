"""Independently realize the closed directed maps in the quadrivalent rim census."""
from collections import defaultdict
from hashlib import sha256

from parquet_decagon_333_closures import verified_code
from parquet_face_domains import canonical_face
from parquet_f_cap_witnesses import add, scale
from parquet_mixed_chains import REAL, trig
from parquet_rim8_frames import neg
from parquet_rim8_lengths import exact_lengths


def realize(facets):
    """Positive shared edge lengths close each face in its specified plane.

    Integrate the directed edges in space and verify every supporting plane
    and labelled corner. Keep the edge lengths so the witness can be replayed.
    """
    columns, names, rays = {}, [], {}
    for ring, word, normal, directions in facets:
        side_labels = []
        for a,b,k,d in zip(ring, ring[1:]+ring[:1], word, directions, strict=True):
            edge = tuple(sorted((a,b)))
            j = columns.setdefault(edge, len(columns))
            side_labels.append((j,k))
            ray = d if a < b else neg(d)
            assert ray == rays.setdefault(edge, ray)
        names.append(side_labels)
    n = len(columns)
    assert all(all(k in (3,6) for _,k in row) or all(k in (4,8) for _,k in row) for row in names)
    pairs = exact_lengths((names,n))
    if pairs is None:
        raise ValueError("Could not certify positive lengths for a candidate closed map")
    root_two = REAL(2).sqrt()
    lengths = [REAL(a) + REAL(b)*root_two for a,b in pairs]

    neighbors = defaultdict(list)
    for (a,b),j in columns.items():
        step = scale(rays[a,b], lengths[j])
        neighbors[a].append((b,step))
        neighbors[b].append((a,neg(step)))
    root = min(neighbors)
    points = {root:(REAL(0),)*3}
    todo = [root]
    while todo:
        a = todo.pop()
        for b,step in neighbors[a]:
            point = add(points[a], step)
            if b in points:
                assert points[b] == point
            else:
                points[b] = point
                todo.append(b)
    assert points.keys() == neighbors.keys()
    ids = {v:i for i,v in enumerate(sorted(points))}
    vertices = [points[v] for v in ids]
    faces = [([ids[v] for v in r], w) for r,w,_,_ in facets]
    # Every nonconstant word here uses the triangular grid and hence admits
    # an equiangular dissection after clipping its 60-degree corners.
    words = [canonical_face(w) for _,w in faces]
    assert all(len(set(w)) == 1 or set(w) == {3,6} for w in words)
    labels = set().union(*map(set, words))
    assert all(120 % k == 0 for k in labels)
    angles = {120//k: (-trig(k,True)[0], trig(k,True)[1]) for k in labels}
    code = sha256(repr(verified_code(vertices, faces, angles)).encode()).hexdigest()
    return {"status":"realized", "unmarked_map_sha256":code, "VEF":(len(vertices),n,len(faces)),
            "facets":[{"vertices":r,"angles":w} for r,w in faces],
            "edge_order":[(ids[a],ids[b]) for a,b in columns],
            "lengths_a_plus_b_sqrt2":[list(map(str,p)) for p in pairs]}
