"""Exact corner-angle belts around H=(3,30,5,5,5,30), modulo reflection."""

import json
from itertools import combinations_with_replacement

from flint import ctx

from parquet_f_cap_witnesses import cross, dot
from parquet_heptagon_belt import extensions
from parquet_hexagon_outer import certify as check_outer
from parquet_hexagon_window import certify as check_window
from parquet_mixed_chains import REAL, edge_admits, trig


def check_five_link(tilted_cosine):
    """Solve for the fifth ray and check all support planes in real QQbar."""
    zero, one = REAL(0), REAL(1)
    half = one/2
    base_cos, base_sin = trig(5, True)
    c = ((one + base_cos)/2).sqrt()  # cos(54 degrees)
    s = ((one - base_cos)/2).sqrt()
    a = c/2 - s*half.sqrt()
    b = s/2 + c*half.sqrt()
    u_minus, u_plus = (c, -s, zero), (c, s, zero)
    w_minus, w_plus = (a, -b, half), (a, b, half)

    # The outer 60-degree sector at the marked edge has the prescribed
    # dihedral. Reflection gives the same test at the other marked edge.
    assert dot(u_minus, u_plus) == base_cos and dot(u_plus, w_plus) == half
    assert (dot(u_minus, w_plus) - base_cos*half)/(base_sin*trig(3, True)[1]) == tilted_cosine

    # The intermediate ray q is 60 degrees from each w ray. Subtracting
    # their dot equations gives q_y=0, then 2*a*q_x+q_z=1. The line
    # meets the unit circle in the following two points.
    assert REAL.gt(b, 0) and REAL.lt(a, 0)
    denom = one + 4*a*a
    candidates = [(zero, zero, one), (4*a/denom, zero, (one - 4*a*a)/denom)]
    convex = []
    for q in candidates:
        rays = [u_minus, u_plus, w_plus, q, w_minus]
        assert all(dot(r,r) == one for r in rays)
        assert [dot(r,rays[(i+1)%5]) for i,r in enumerate(rays)] == [base_cos] + [half]*4
        assert all(REAL.gt(r[0] + 2*r[2], 0) for r in rays)  # common open hemisphere
        convex.append(all(
            REAL.gt(dot(cross(r,rays[(i+1)%5]),p), 0)
            for i,r in enumerate(rays) for j,p in enumerate(rays)
            if j != i and j != (i+1)%5
        ))
    assert convex == [False, True]


def certify():
    ctx.prec = 192
    upright = (4, 4)
    assert check_window() == (upright,)*3  # v5,v0,v1
    right = (REAL(0), REAL(1))
    tilted = (-(REAL(2)/3).sqrt(), (REAL(1)/3).sqrt())
    # At each outside 5 (v2,v4), degree five would give four 3s, but
    # the fixed 4 at the 30 cannot pair with a 3 on that face. At any
    # 5, no label n>60 fits: an accompanying 3 in degree three fails
    # the triangle inequality, while a 4 or larger exceeds 360 degrees;
    # degree four or higher already exceeds 360 with the smallest angles.
    assert not edge_admits(4, 3)
    arms = list(extensions(5, upright, right))
    assert arms == [(upright, right), ((4,3,3), tilted)]
    middle = {arm:list(extensions(5,arm,fold)) for arm,fold in arms}
    check_five_link(tilted[0])
    rows = []
    for (left, x), (right_arm, y) in combinations_with_replacement(arms, 2):
        states = [state for state, fold in middle[left]
                  if fold == y and edge_admits(state[-1], right_arm[-1])]
        # Only (5,3,3,3,3) can have degree five at a 5.
        if edge_admits(left[-1],3) and edge_admits(right_arm[-1],3):
            assert x == y == tilted
            states.append((3,3,3,3))
        for state in states:
            ring = (upright, upright, left, state, right_arm[::-1], upright)
            rows.append({"corner_states":ring,
                         "tilted_edge_indices":[i for i,f in ((2,x),(3,y)) if f == tilted],
                         "degrees":[len(corner)+1 for corner in ring]})
    assert [(r["corner_states"][3],r["tilted_edge_indices"]) for r in rows] == [
        (upright,[]), ((4,3,3),[3]), ((3,3,3,3),[2,3])]
    outer = check_outer()
    assert outer["double_tilted_belts_in_closed_polyhedra"] == 0
    for row in rows:
        row["occurs_in_closed_PP"] = len(row["tilted_edge_indices"]) < 2
    return {"face":(3,30,5,5,5,30), "local_belts_up_to_reflection":len(rows),
            "local_belts_with_fixed_indices":sum(2 if len(r["tilted_edge_indices"])==1 else 1 for r in rows),
            "belts_in_closed_PP_up_to_reflection":sum(r["occurs_in_closed_PP"] for r in rows),
            "double_tilt_obstruction":outer,
            "convention":"At each corner the state lists the other sectors in order "
                         "from the incoming edge of H to the outgoing edge. Edge i joins i to i+1.",
            "belts":rows}


if __name__ == "__main__":
    print(json.dumps(certify(),indent=2))
