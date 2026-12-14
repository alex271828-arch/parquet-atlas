"""Count corner-angle rings about Pryakhin's nine-sided face.

Run with Python 3.10+ and python-flint. A ring records the two neighboring
corner labels at each vertex of the marked face. A neighboring face word
only has to exist. Its choice and any of its possible metrics are deferred.
"""

import json
from collections import Counter
from functools import cache
from itertools import product
from math import lcm, prod

from flint import arb, ctx, fmpq, fmpz_poly
from parquet_face_domains import get_catalogue


FACE = (5, 30, 6, 6, 30, 30, 6, 6, 30)
LABELS = range(3, 61)
# All unequal unordered consecutive pairs in Lemma 1, pp. 111–112,
# https://www.mathnet.ru/eng/znsl2750 . The constant words supply (n,n).
MIXED_PAIRS = {(3, 6), (3, 12), (3, 30), (4, 12), (5, 30), (6, 12), (6, 30)}
DEN = lcm(*LABELS)
ANGLE = {n: DEN - 2 * (DEN // n) for n in LABELS}  # radians in units pi/DEN


@cache
def stars(face):
    states = []
    for left, right in product(LABELS, repeat=2):
        angles = (ANGLE[face], ANGLE[left], ANGLE[right])
        if 2 * max(angles) < sum(angles) < 2 * DEN:
            states.append((left, right))
    return states


@cache
def trig_ball(n):
    r = fmpq(n - 2, n)
    return arb.cos_pi_fmpq(r), arb.sin_pi_fmpq(r)


@cache
def dihedral_ball(face, side, opposite):
    c1, s1 = trig_ball(face)
    c2, s2 = trig_ball(side)
    c3, _ = trig_ball(opposite)
    return (c3 - c1 * c2) / (s1 * s2)


@cache
def cyclotomic(order):
    return fmpz_poly.cyclotomic(order)


@cache
def exact_trig(n, order):
    # X is a primitive order-th root. Return twice the cosine and sine
    # of pi-2*pi/n as elements of Z[X]/Phi_order.
    modulus = cyclotomic(order)
    step = order // n

    def root_power(k):
        return fmpz_poly([0] * (k % order) + [1]) % modulus

    cosine = -root_power(step) - root_power(-step)
    sine = root_power(step - order // 4) - root_power(-step - order // 4)
    return cosine, sine


def exact_ratio(labels, order):
    a, b, c = labels
    ca, sa = exact_trig(a, order)
    cb, sb = exact_trig(b, order)
    cc, _ = exact_trig(c, order)
    return 2 * cc - ca * cb, sa * sb


@cache
def same_dihedral(first, second):
    if first == second:
        return True
    if not dihedral_ball(*first).overlaps(dihedral_ball(*second)):
        return False
    # Overlapping enclosures are settled algebraically, with no tolerance.
    order = lcm(4, *first, *second)
    p, q = exact_ratio(first, order)
    r, s = exact_ratio(second, order)
    return (p * s - r * q) % cyclotomic(order) == 0


@cache
def transitions(a, b, match_dihedrals, catalogue=get_catalogue()):
    # Group target stars by the incoming label so unsupported face edges
    # never reach the dihedral test or become part of a ring.
    by_left = {}
    for target in stars(b):
        by_left.setdefault(target[0], []).append(target)
    result = {}
    for left, right in stars(a):
        following = []
        for other_left in sorted(catalogue.neighbors(right)):
            for target in by_left.get(other_left, ()):
                if not match_dihedrals or same_dihedral(
                    (a, right, left), (b, other_left, target[1])
                ):
                    following.append(target)
        result[left, right] = following
    return result


def totals(oriented, fixed):
    if (oriented + fixed) % 2:
        raise ArithmeticError("Nonintegral reflection orbit count")
    return dict(oriented=oriented, reflection_fixed=fixed,
                up_to_reflection=(oriented + fixed) // 2)


def count_cycles(edges):
    oriented = fixed = 0
    for start in stars(FACE[0]):
        paths = {start: 1}
        for i, edge in enumerate(edges[:-1]):
            next_paths = Counter()
            for state, count in paths.items():
                for neighbor in edge[state]:
                    next_paths[neighbor] += count
            paths = next_paths
            # A reflection fixes corner 0 and bisects the opposite edge 4.
            # The first four transitions then determine both half-rings.
            if i == 3 and start == start[::-1]:
                fixed += sum(count for s, count in paths.items() if s[::-1] in edges[4][s])
        oriented += sum(count for s, count in paths.items() if start in edges[-1][s])
    return totals(oriented, fixed)


def surviving_rings(edges):
    def extend(path):
        i = len(path) - 1
        if len(path) == len(FACE):
            if path[0] in edges[i][path[-1]]:
                yield path
            return
        for neighbor in edges[i][path[-1]]:
            yield from extend(path + [neighbor])

    for state in stars(FACE[0]):
        yield from extend([state])


def census():
    ctx.prec = 128
    sizes = [len(stars(f)) for f in FACE]
    fixed_starts = sum(left == right for left, right in stars(FACE[0]))
    raw = totals(prod(sizes), fixed_starts * prod(sizes[1:5]))
    sides = list(zip(FACE, FACE[1:] + FACE[:1]))
    word_edges = [transitions(a, b, False) for a, b in sides]
    fold_edges = [transitions(a, b, True) for a, b in sides]
    folds = count_cycles(fold_edges)
    survivors = list(surviving_rings(fold_edges))
    if len(survivors) != folds["oriented"]:
        raise ArithmeticError("Explicit enumeration disagrees with cycle count")
    return {
        "face": FACE,
        "ordered_corner_choices": dict(zip(FACE, sizes)),
        "stage_1_trivalent_stars": raw,
        "stage_2_face_words": count_cycles(word_edges),
        "stage_3_dihedrals": folds,
        "oriented_surviving_patterns": survivors,
    }


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
