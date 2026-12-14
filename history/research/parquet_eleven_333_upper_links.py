"""Local obstructions above the rim of a (3,3,3) eleven-gon layer.

Run with Python 3.10 and python-flint. A nonempty upper face menu
expresses only the necessary link tests at its first off-rim corners.
"""

import json
from itertools import product

from flint import arb, ctx

from parquet_hp_outer import ball, edge_possible
from parquet_mixed_chains import REAL, tri_cos
from parquet_trivalent_ring import ANGLE, DEN, transitions, trig_ball


def dodecagon_gaps():
    """Enclose outer spherical-link gaps by constructing their two unit rays."""
    x = ball(tri_cos(3, 5, 12, True))
    y = (1 - x*x).sqrt()
    c, s = trig_ball(3)
    rows = []
    # Rays from the triangle apex to its base vertices have directions
    # (1,0,0) and (c,s,0). At each one fold the flanking ray through
    # the known dihedral; convexity places both rays above the face plane.
    for a, b, lo in ((5, 5, 67), (5, 30, 29)):
        ca, sa = trig_ball(a)
        cb, sb = trig_ball(b)
        left = (ca, sa*x, sa*y)
        right = (c*cb+s*sb*x, s*cb-c*sb*x, sb*y)
        gap = sum(u*v for u, v in zip(left, right)).acos()*180/arb.pi()
        assert lo < gap < lo+1
        rows.append({"panel": "triangle", "adjacent_labels": [a, b],
                     "open_gap_interval_degrees": [lo, lo+1]})
    # At a trapezoid's far corner put the spoke along the x-axis. One
    # end ray is in the trapezoid plane, the other in the flanking plane.
    ch, sh = trig_ball(6)
    for a, lo in ((5, 123), (30, 70)):
        ca, sa = trig_ball(a)
        gap = (ch*ca+sh*sa*x).acos()*180/arb.pi()
        assert lo < gap < lo+1
        rows.append({"panel": "trapezoid", "adjacent_labels": [a],
                     "open_gap_interval_degrees": [lo, lo+1]})
    return rows


def certify():
    ctx.prec = 192
    # The lower sectors consume 180 degrees. A continuation above the rim
    # has exactly two new faces at each vertex. Their angles sum to more
    # than the planar rim angle and less than 180 degrees.
    menus = {
        rim: [s for s in product((3, 4, 5), repeat=2)
              if ANGLE[rim] < ANGLE[s[0]] + ANGLE[s[1]] < DEN]
        for rim in (6, 12)
    }
    assert menus == {6: [(3, 4), (3, 5), (4, 3), (5, 3)],
                     12: [(3, 5), (5, 3)]}
    mixed = transitions(12, 6, True)
    assert all(b not in mixed[a] for a in menus[12] for b in menus[6])
    for rim, states in menus.items():
        following = transitions(rim, rim, True)
        for s in states:
            assert [t for t in states if t in following[s]] == [s[::-1]]

    # Hence a constant rim has alternating 3--3 and m--m edges with one
    # global m. The cosine law on its upper trivalent link fixes the spoke
    # dihedral common to the m-face and its adjacent 3-face.
    results = []
    triangle, trapezoid = (3, 3, 3), (3, 3, 6, 6)
    for rim, m in ((12, 5), (6, 4), (6, 5)):
        spoke = ball(tri_cos(3, m, rim, True))
        at_three = edge_possible((3, 3), m, m, spoke, spoke, details=True)
        at_other = edge_possible((m, m), 3, 3, spoke, spoke, details=True)
        expected_at_three = {
            (12, 5): [],
            (6, 4): [(triangle, 4, 4), (trapezoid, 4, 4)],
            (6, 5): [(trapezoid, 5, 5)],
        }
        assert at_three == expected_at_three[rim, m]
        next_labels = (3,) if rim == 12 else (3, 6)
        assert at_other == [((m,)*m, a, b) for a, b in product(next_labels, repeat=2)]
        results.append({
            "rim_label": rim, "alternating_with_3": m,
            "3_3_face_word_and_two_adjacent_far_labels": at_three,
            "other_face_word_and_two_adjacent_far_labels": at_other,
        })
    # All six TTTTTT rim edges lie on growing panels. At an ordinary base
    # edge of such a panel its fold cosine is tri_cos(12,6,3); parallel
    # horizontal sections give the supplementary lower fold at the rim.
    # Five of the six rim edges lie on these ordinary growing panels,
    # including at least two of the three 3--3 edges of either phase.
    lower_rim_cosine = -tri_cos(12, 6, 3, True)
    assert REAL.lt(lower_rim_cosine, 0)
    hexagon_folds = {}
    for m in (4, 5):
        cosines = [tri_cos(6, f, other, True) for f, other in ((3, m), (m, 3))]
        # A convex maximal edge requires lower_fold + upper_fold < pi.
        # Equivalently cos(upper_fold) > -cos(lower_fold).
        hexagon_folds[m] = [bool(REAL.gt(x, -lower_rim_cosine)) for x in cosines]
    assert hexagon_folds == {4: [True, True], 5: [False, True]}
    return {
        "upper_sector_menus": menus,
        "compatible_upper_transitions_on_a_12_6_edge": 0,
        "mixed_rim_forces_a_single_facet": True,
        "dodecagonal_rim_forces_a_single_facet": True,
        "dodecagonal_outer_gaps": dodecagon_gaps(),
        "constant_rim_upper_face_menus": results,
        "hexagon_strict_convexity_on_3_edge_and_alternate_edge": hexagon_folds,
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
