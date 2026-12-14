"""Exact rooted facet orderings of the five-face PP catalogue.

A root is a starting face, first corner and direction. Across the edge u,v
the newly encountered face starts with v,u. Faces are processed in order
of discovery and edges in cyclic face order. Original vertices are numbered
on first appearance in that list of rows. A word records every vertex,
edge and face incidence and every corner angle, so equal rooted words give
an explicit angle-preserving isomorphism, also allowing reflections. Any
isomorphism takes a chosen root to a root giving the same word.

The roots cover every oriented corner of every pentagon when p>0, and of
every face when p=0. This is intended for blocking an unrooted type in a
solver which chooses one such root and imposes the same ordering.
"""
import argparse
from zipfile import ZipFile

from parquet_decode_host import fingerprint, polygon_kind, project_code
from parquet_f_cap_witnesses import oriented_faces
from parquet_icosa_archive import ARCHIVE, source_maps


def load_catalogue(pentagons=6):
    """Return {project ID: [(ring, angles in degrees), ...]} for this count."""
    catalogue = {}
    with ZipFile(ARCHIVE) as archive:
        for _, uid, facets in source_maps(archive):
            if sum(len(ring) == 5 for ring, _ in facets) == pentagons:
                if uid in catalogue:
                    raise ValueError(f"Duplicate archive ID: {uid}")
                catalogue[uid] = facets
    return catalogue


def rooted_words(facets, p=6):
    """Return all distinct tuples of (kind, vertex tuple, angle tuple) rows."""
    faces = oriented_faces([(tuple(ring), tuple(angles)) for ring, angles in facets])
    kinds = [polygon_kind(angles) for _, angles in faces]
    if kinds.count("P") != p:
        raise ValueError("The pentagon count disagrees with the supplied map")
    roots = [i for i, kind in enumerate(kinds) if p == 0 or kind == "P"]
    words = set()
    for reverse in (False, True):
        oriented = [(ring[::-1], angles[::-1]) if reverse else (ring, angles)
                    for ring, angles in faces]
        starts = {(v, ring[(j+1) % len(ring)]): (i, j)
                  for i, (ring, _) in enumerate(oriented) for j, v in enumerate(ring)}
        rotations = {}
        for i, (ring, angles) in enumerate(oriented):
            neighbors = tuple(starts[w, v] for v, w in zip(ring, ring[1:]+ring[:1]))
            for j in range(len(ring)):
                rotations[i, j] = (ring[j:]+ring[:j], angles[j:]+angles[:j],
                                   neighbors[j:]+neighbors[:j])
        for first in roots:
            for corner in range(len(oriented[first][0])):
                queue = [(first, corner)]
                seen = {first}
                numbers = {}
                rows = []
                for i, j in queue:
                    ring, angles, neighbors = rotations[i, j]
                    numbered = tuple(numbers.setdefault(v, len(numbers)) for v in ring)
                    rows.append((kinds[i], numbered, angles))
                    for other, start in neighbors:
                        if other not in seen:
                            seen.add(other)
                            queue.append((other, start))
                if len(rows) != len(faces):
                    raise ValueError("The face adjacency graph is disconnected")
                words.add(tuple(rows))
    return words


def verify(p):
    """Cross-check ID, cyclic order, reflection, relabelling and distinctness."""
    catalogue = load_catalogue(p)
    signatures = set()
    total = 0
    for uid, facets in catalogue.items():
        if fingerprint(project_code(facets)) != uid:
            raise ValueError(f"Project fingerprint mismatch: {uid}")
        words = rooted_words(facets, p)
        changed = []
        for i, (ring, angles) in enumerate(reversed(facets)):
            ring = tuple(-3*v-7 for v in ring)
            angles = tuple(angles)
            cut = i % len(ring)
            ring = ring[cut:]+ring[:cut]
            angles = angles[cut:]+angles[:cut]
            changed.append((ring[::-1], angles[::-1]) if i % 2 else (ring, angles))
        if rooted_words(changed, p) != words:
            raise ValueError(f"Relabelling changed the rooted language: {uid}")
        signature = min(words)
        if signature in signatures:
            raise ValueError(f"Two archive entries have the same map: {uid}")
        signatures.add(signature)
        total += len(words)
    return {"pentagons": p, "types": len(catalogue), "rooted_words": total}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pentagons", type=int, default=6)
    args = parser.parse_args()
    print(verify(args.pentagons))
