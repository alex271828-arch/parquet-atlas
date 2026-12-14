"""Three-stage trivalent ring census on Pryakhin's 19 nonconstant face words.

Run with python3.10 parquet_trivalent_survey.py (requires python-flint).
The default reproduces the historical 19-face census. Use --residual for
the unclassified faces, or --face 4 12 12 4 12 12 12 12 for one residual
seed. All modes use the original corner label range 3 through 60.
"""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, prod

from flint import ctx

from parquet_face_domains import (
    CLASSIFIED_NONCONSTANT, FACES, canonical_face, get_catalogue, relabel,
)
from parquet_trivalent_ring import LABELS, MIXED_PAIRS, stars, transitions


def check_dictionary():
    assert len(FACES) == 19
    assert all(sum(Fraction(1, n) for n in face) == 1 for face in FACES)
    canonical = {min(relabel(face, k, d) for k in range(len(face)) for d in (1, -1))
                 for face in FACES}
    assert len(canonical) == len(FACES)
    mixed = {tuple(sorted((a, b))) for face in FACES
             for a, b in zip(face, face[1:] + face[:1]) if a != b}
    assert mixed == MIXED_PAIRS


NEIGHBORS = {a: get_catalogue().neighbors(a) for a in LABELS}


def advance(paths, states, catalogue=get_catalogue()):
    # Count continuations by the outgoing label of the last star. Each
    # possible next left label counts once, regardless of its face-word witnesses.
    available = Counter()
    for (_, right), count in paths.items():
        for left in catalogue.neighbors(right):
            available[left] += count
    return {s: available[s[0]] for s in states if s[0] in available}


@cache
def rotation_counts(period, catalogue=get_catalogue()):
    raw = prod(len(stars(a)) for a in period)
    # Put a corner with the fewest possible states first to shorten the sum.
    pivot = min(range(len(period)), key=lambda i: len(stars(period[i])))
    word = period[pivot:] + period[:pivot]
    initial = stars(word[0])
    compatible = 0
    for first_left in sorted({s[0] for s in initial}):
        paths = {s: 1 for s in initial if s[0] == first_left}
        for label in word[1:]:
            paths = advance(paths, stars(label), catalogue)
        compatible += sum(count for (_, right), count in paths.items()
                          if catalogue.admits_edge(first_left, right))
    return raw, compatible


def reflection_counts(face, offset, catalogue=get_catalogue()):
    # The half-ring between reflection axes determines the entire ring.
    # An axis through a vertex forces left=right. An axis bisecting an edge
    # forces equal endpoint labels on a face from the current catalogue.
    n = len(face)
    start, end = (offset + 1) // 2, (offset + n) // 2
    raw = 1
    paths = {}
    for i in range(start, end + 1):
        states = stars(face[i % n])
        if (2 * i - offset) % n == 0:
            states = [s for s in states if s[0] == s[1]]
        raw *= len(states)
        if i == start and offset % 2:
            states = [s for s in states if catalogue.admits_edge(s[0], s[0])]
        if i == end and (offset + n) % 2:
            states = [s for s in states if catalogue.admits_edge(s[1], s[1])]
        paths = {s: 1 for s in states} if i == start else advance(paths, states, catalogue)
    return raw, sum(paths.values())


def exact_rings(face, catalogue=get_catalogue()):
    if canonical_face(tuple(face)) in catalogue.excluded:
        raise ValueError("The marked face has been excluded from this catalogue")
    # Start at the edge with the fewest exact transitions, then restore the
    # source's indexing for each output pattern.
    edges = [transitions(a, b, True, catalogue) for a, b in zip(face, face[1:] + face[:1])]
    pivot = min(range(len(face)), key=lambda i: sum(map(len, edges[i].values())))
    ordered = edges[pivot:] + edges[:pivot]

    def extend(path):
        edge = ordered[len(path) - 1]
        if len(path) == len(face):
            if path[0] in edge[path[-1]]:
                yield path[-pivot:] + path[:-pivot] if pivot else path
            return
        for neighbor in edge[path[-1]]:
            yield from extend(path + (neighbor,))

    return {p for start in ordered[0] for p in extend((start,))}


def move_pattern(pattern, offset, direction):
    moved = relabel(pattern, offset, direction)
    return moved if direction == 1 else tuple(state[::-1] for state in moved)


def count_face(face, catalogue=get_catalogue()):
    n = len(face)
    symmetries = [(k, d) for d in (1, -1) for k in range(n) if relabel(face, k, d) == face]
    rings = exact_rings(face, catalogue)
    representatives = {min(move_pattern(p, k, d) for k, d in symmetries) for p in rings}
    fixed = []
    for k, d in symmetries:
        if d == 1:
            raw, word = rotation_counts(face[:gcd(n, k)], catalogue)
        else:
            raw, word = reflection_counts(face, k, catalogue)
        moved = {p: move_pattern(p, k, d) for p in rings}
        assert set(moved.values()) == rings
        exact = sum(p == q for p, q in moved.items())
        fixed.append(dict(offset=k, direction=d, stars=raw, face_words=word, dihedrals=exact))

    fields = ("stars", "face_words", "dihedrals")
    totals = {field: sum(s[field] for s in fixed) for field in fields}
    assert all(total % len(fixed) == 0 for total in totals.values())
    orbits = {field: total // len(fixed) for field, total in totals.items()}
    assert orbits["dihedrals"] == len(representatives)
    if catalogue.admits_edge(4, 4):
        assert ((4, 4),) * n in representatives
    return {
        "face": face, "symmetry_order": len(symmetries), "rings_up_to_symmetry": orbits,
        "fixed_by_symmetry": fixed, "surviving_patterns": sorted(representatives),
    }


def census(catalogue=get_catalogue()):
    ctx.prec = 128
    check_dictionary()
    rows = [count_face(face, catalogue) for face in FACES
            if canonical_face(face) not in catalogue.excluded]
    result = {
        "source": "https://www.mathnet.ru/eng/znsl2750",
        "corner_labels": [min(LABELS), max(LABELS)],
        "convention": "A ring records (left, right) neighboring angles as polygon labels "
                      "at each corner in the listed face order. Neighboring face words are "
                      "existential. Symmetries preserve the face word and reverse each pair "
                      "under reflection. Each listed pattern is a canonical local survivor.",
        "counts_summed_over_face_types": {
            key: sum(row["rings_up_to_symmetry"][key] for row in rows)
            for key in ("stars", "face_words", "dihedrals")
        },
        "faces": rows,
    }
    if catalogue.excluded:
        result["excluded_face_types"] = sorted(catalogue.excluded)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--residual", action="store_true", help="survey all remaining seed types")
    parser.add_argument("--face", type=int, nargs="+", metavar="N",
                        help="survey this seed with the classified face types excluded")
    args = parser.parse_args()
    excluded = CLASSIFIED_NONCONSTANT if args.residual or args.face else frozenset()
    catalogue = get_catalogue(excluded)
    if args.face:
        face = tuple(args.face)
        if canonical_face(face) not in {canonical_face(f) for f in FACES} - catalogue.excluded:
            parser.error("the seed must be a remaining nonconstant parquet face type")
        ctx.prec = 128
        result = count_face(face, catalogue)
        result["corner_labels"] = [min(LABELS), max(LABELS)]
        result["excluded_face_types"] = sorted(catalogue.excluded)
    else:
        result = census(catalogue)
    print(json.dumps(result, indent=2))
