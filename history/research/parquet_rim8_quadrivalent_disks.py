"""Build the forced whole-face disk for each choice on a quadrivalent octagon rim.

All gluings use the prescribed angles and the outward normals of maximal
facets. No side length is selected. A repeated normal forces a single
polygon with the same cyclic labels and the same oriented side directions.
"""
from collections import Counter
from functools import cache
from itertools import product

from parquet_rim8_boundary import oriented_disk
from parquet_rim8_cupola import octagonal_arcs
from parquet_rim8_frames import face_frames
from parquet_rim8_layer_links import assignment_obstruction, word_domains
from parquet_rim8_lengths import CATALOGUE, disk_topology, exact_lengths, identify, intervals, patch
from parquet_sixty_six_belts import reverse_arc


@cache
def strip_words(path):
    edges, corners = word_domains(path)
    fixed = tuple(menu[0] for menu in corners)
    assert all(len(menu) == 1 for menu in corners)
    return tuple(choice for choice in product(*edges)
                 if assignment_obstruction(path, choice, fixed) is None)


def interval_assignments(paths):
    """Use all rooted words on both the internal edges and the three bridges."""
    menus = []
    for strip, (_, segment) in zip(paths, tuple(intervals(paths))[3::4], strict=True):
        bridges = tuple(w for w in CATALOGUE.corner_words(segment[0])
                        if w[:len(segment)] == segment)
        menus.extend((strip_words(strip), tuple((w,) for w in bridges)))
    for parts in product(*menus):
        yield sum(parts, ())


def reflection_word_key(paths, words):
    """Quotient a rooted choice by the stabilizer of its angular rim.

    Reflection takes free octagon vertex j to 11-j. The interval starting
    thereupon at 10-j traverses the original segment in the opposite order.
    Its new first corner is the last corner of that segment.
    """
    if paths != tuple(reverse_arc(p) for p in reversed(paths)):
        return words
    reflected = [None] * len(words)
    for j, ((_, segment), word) in enumerate(zip(intervals(paths), words, strict=True)):
        reflected[(10-j) % 12] = tuple(
            word[(len(segment)-1-k) % len(word)] for k in range(len(word)))
    return min(words, tuple(reflected))


def forced_disk(paths, words):
    """Glue shared sides and equal rays before certifying intrinsic closure."""
    faces, seams = patch(paths, interval_words=words)
    model = identify(faces, seams, enforce=True)
    if model is None:
        raise ValueError("The prescribed whole faces require a different disk topology")
    disk = oriented_disk(model, face_frames(paths), join_coincident_rays=True)
    assert disk_topology([ring for ring, _, _, _ in disk])

    edge_ids = {}
    entries = []
    for ring, labels, _, _ in disk:
        face = []
        for a, b, label in zip(ring, ring[1:]+ring[:1], labels, strict=True):
            edge = frozenset((a, b))
            face.append((edge_ids.setdefault(edge, len(edge_ids)), label))
        entries.append(face)
    # The positive solution is rechecked exactly over Q(sqrt(2)). A solver
    # failure cannot be used to discard a branch of the geometric search.
    if exact_lengths((entries, len(edge_ids))) is None:
        raise ValueError("Missing positive shared-length certificate for the forced disk")
    return disk


def disk_candidates(rim, arcs=None, counts=None):
    """Yield every remaining rooted interval assignment and its complete disk."""
    if arcs is None:
        arcs = octagonal_arcs()
    if counts is None:
        counts = Counter()
    paths = tuple(arcs[j-1] for j in rim)
    for words in interval_assignments(paths):
        counts["strip_and_bridge_assignments"] += 1
        disk = forced_disk(paths, words)
        counts["disks"] += 1
        yield words, disk
