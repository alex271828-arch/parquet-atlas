"""Necessary edgewise fold-range test for strict convex trivalent/four-valent links.

Run with python3.10 and python-flint. Counts compatible single-edge projections;
joint quadrilateral relations around the marked face are a separate test.
"""

import json
from collections import Counter
from functools import cache
from math import lcm

from flint import ctx, fmpq_poly

from parquet_mixed_counts import FACE, NEIGHBORS, mixed_stars
from parquet_trivalent_ring import (
    ANGLE, DEN, cyclotomic, dihedral_ball, exact_trig, same_dihedral, totals, trig_ball,
)


def quad_constraints(face, state, trig):
    # Spherical quadrilateral O-P-R-Q has sides A=OP (marked), B=OQ,
    # C=PR, D=QR. The edge dihedral is the angle at O. If z=cos(O),
    # then x=cos(PQ)=base+scale*z. The open inequalities below mean
    # -1<z<1, both triangles nondegenerate, and the angles at P,Q < pi.
    ca, sa = trig(face)
    cb, sb = trig(state[0])
    cc, sc = trig(state[-1])
    cd, sd = trig(state[1])
    base, scale = ca * cb, sa * sb
    p_slope, q_slope = ca * sc + cc * sa, cb * sd + cd * sb
    return [
        (1, 1), (1, -1),
        (base - cc * cd + sc * sd, scale),
        (cc * cd + sc * sd - base, -scale),
        (cb * sc + cd * sa - p_slope * base, -p_slope * scale),
        (ca * sd + cc * sb - q_slope * base, -q_slope * scale),
    ]


@cache
def projected_interval(face, state):
    if len(state) == 2:
        value = dihedral_ball(face, *state)
        return value, value
    low, high = -1, 1
    zero_slopes = (False, False, ANGLE[face] + ANGLE[state[-1]] == DEN,
                   ANGLE[state[0]] + ANGLE[state[1]] == DEN)
    for (a, b), zero in zip(quad_constraints(face, state, trig_ball)[2:], zero_slopes):
        if b > 0:
            low = (-a / b).max(low)
        elif b < 0:
            high = (-a / b).min(high)
        else:
            # For our angle alphabet an ambiguous slope must be an exact zero.
            # Then the strict intercept follows also from the positive defect.
            if not zero or not a > 0:
                raise ArithmeticError("Undecided constant convexity constraint")
    return low, high


def pin(face, state, trig):
    ca, sa = trig(face)
    cb, sb = trig(state[0])
    cc, _ = trig(state[1])
    return cc - ca * cb, sa * sb


def exact_contact(f, s, g, t):
    # The certified ball projections overlap or touch. Decide all strict
    # inequalities in their common real cyclotomic field when a sign is unclear.
    order = lcm(4, f, *s, g, *t)
    modulus = fmpq_poly(cyclotomic(order))

    @cache
    def polynomial_trig(n):
        cosine, sine = exact_trig(n, order)
        return fmpq_poly(cosine) / 2, fmpq_poly(sine) / 2

    def sign(ball, poly):
        if ball > 0:
            return 1
        if ball < 0:
            return -1
        if fmpq_poly(poly) % modulus == 0:
            return 0
        raise ArithmeticError("Increase ctx.prec to separate a nonzero sign")

    def paired_constraints(a, star):
        return list(zip(quad_constraints(a, star, trig_ball),
                        quad_constraints(a, star, polynomial_trig)))

    if len(s) == 2 or len(t) == 2:
        if len(t) == 2:
            f, s, g, t = g, t, f, s
        p, q = pin(f, s, trig_ball)
        pp, qq = pin(f, s, polynomial_trig)
        return all(sign(a*q+b*p, aa*qq+bb*pp) > 0
                   for (a,b),(aa,bb) in paired_constraints(g,t))

    lower, upper = [], []
    for data in paired_constraints(f,s) + paired_constraints(g,t):
        (a,b),(aa,bb) = data
        direction = sign(b, bb)
        if direction > 0:
            lower.append(data)
        elif direction < 0:
            upper.append(data)
        elif sign(a, aa) <= 0:
            return False
    for (a,b),(aa,bb) in lower:
        for (c,d),(cc,dd) in upper:
            if sign(b*c-a*d, bb*cc-aa*dd) <= 0:
                return False
    return True


@cache
def edge_allowed(f, s, g, t):
    if t[0] not in NEIGHBORS[s[-1]]:
        return False
    # Put the shared side first in both corner states.
    s = s[::-1]
    if len(s) == len(t) == 2:
        return same_dihedral((f, *s), (g, *t))
    low, high = projected_interval(f, s)
    lower, upper = projected_interval(g, t)
    if low > upper or lower > high:
        return False
    if low < upper and lower < high:
        return True
    return exact_contact(f, s, g, t)


@cache
def edges(f, g):
    return {s: tuple(t for t in mixed_stars(g) if edge_allowed(f,s,g,t))
            for s in mixed_stars(f)}


def ring_counts(reflect):
    word = FACE[:5] if reflect else FACE[1:] + FACE[:1]
    counts = Counter()
    for start in mixed_stars(word[0]):
        if reflect and start != start[::-1]:
            continue
        paths = {(start, int(len(start) == 3)): 1}
        for f, g in zip(word, word[1:]):
            follow = edges(f,g)
            new = Counter()
            for (state,k), count in paths.items():
                for other in follow[state]:
                    new[other,k + (2 if reflect else 1) * int(len(other) == 3)] += count
            paths = new
        for (state,k), count in paths.items():
            end_face = word[-1] if reflect else word[0]
            end_state = state[::-1] if reflect else start
            if end_state in edges(word[-1],end_face)[state]:
                counts[k] += count
    return counts


def census():
    ctx.prec = 128
    oriented, fixed = ring_counts(False), ring_counts(True)
    return {k: totals(oriented[k], fixed[k]) for k in range(10)}


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
