"""Certify the local 30-5-30 window in the mixed nine-sided parquet belt.
Run with Python 3.10 and python-flint. Every corner may have degree 3 or 4.

At either 30-corner write A,B,C,D for its convex spherical link in cyclic
order. AB = 168 degrees and BC = CD = DA = 60 degrees. The incident belt
dihedral at A is x = BAD. BD < 120 degrees by the triangle inequality,
so the spherical cosine law gives cos(x) > -tan(6 degrees)/sqrt(3).
Extend AD past D to C' with DC' = 60 degrees. Convexity gives
angle(BDC) < angle(BDC') = pi - angle(BDA), so BC' > BC = 60 degrees.
The cosine law in ABC' (AC' = 120 degrees) gives the opposite bound
cos(x) < tan(6 degrees)/sqrt(3). The same bounds hold at B by reversal.
"""

from itertools import product

from flint import arb, ctx, fmpq

from parquet_trivalent_ring import (
    ANGLE, DEN, LABELS, MIXED_PAIRS, dihedral_ball, stars, trig_ball,
)


def quad_stars(face):
    possible = [k for k in LABELS if ANGLE[face] + ANGLE[k] + 2*ANGLE[3] < 2*DEN]
    for state in product(possible, repeat=3):
        sizes = [ANGLE[k] for k in (face, *state)]
        if 2 * max(sizes) < sum(sizes) < 2 * DEN:
            yield state


def compatible(a, b):
    return a == b or tuple(sorted((a, b))) in MIXED_PAIRS


def certify():
    ctx.prec = 128
    assert list(quad_stars(30)) == [(3, 3, 3)]
    limit = (arb.sin_pi_fmpq(fmpq(1, 30)) / arb.cos_pi_fmpq(fmpq(1, 30))
             / arb(3).sqrt())
    bound = arb(1) / 16
    assert limit < bound

    def dihedral_on_30(state):
        if len(state) == 3:
            return (-bound).union(bound), (1-bound*bound).sqrt().union(arb(1))
        cosine = dihedral_ball(30, state[0], state[1])
        return cosine, (1-cosine*cosine).sqrt()

    side_states = stars(30) + list(quad_stars(30))
    center_states = stars(5) + list(quad_stars(5))
    ca, sa = trig_ball(5)
    survivors = []
    compatible_windows = 0
    for left, center, right in product(side_states, center_states, side_states):
        l, r = center[0], center[-1]
        if not (compatible(left[-1], l) and compatible(r, right[0])):
            continue
        compatible_windows += 1
        cx, sx = dihedral_on_30(left[::-1])
        cy, sy = dihedral_on_30(right)
        if len(center) == 2:
            if not (cx.overlaps(dihedral_ball(5,l,r)) and
                    cy.overlaps(dihedral_ball(5,r,l))):
                continue
        else:
            # Put the marked rays in the xy-plane at angle a=108 degrees.
            # The remaining two unit rays enclose the middle face angle.
            cl, sl = trig_ball(l)
            cr, sr = trig_ball(r)
            cm, _ = trig_ball(center[1])
            dot = ca*cl*cr + sa*(cl*sr*cy + sl*cr*cx) + sl*sr*(sx*sy - ca*cx*cy)
            if not dot.overlaps(cm):
                continue
        survivors.append((left,center,right))
    # The interval boxes give an upper bound. The remaining window has
    # exactly right dihedrals at both common edges by the trivalent law.
    assert survivors == [((4,4),(4,4),(4,4))], survivors
    return {"word_compatible_30_5_30_windows": compatible_windows,
            "surviving_windows": survivors}


if __name__ == "__main__":
    print(certify())
