"""Strict five-valent joins at a right corner of A=(4,12^2,4,12^4).

The four other sectors are all 60 degrees by positive angular defect.
Both runs of 150-degree corners have even length, so each exposes the
same label and fold at both ends. Test every pair of allowed run ends.
Run with python3.10 and python-flint.
"""
import json
from itertools import combinations_with_replacement, product

from flint import arb, ctx

from parquet_decagon_belts import Q
from parquet_face_domains import get_catalogue
from parquet_hp_window import quad_domain
from parquet_layer_links import cross, dot
from parquet_mixed_chains import REAL
from parquet_right_octagon_belts import RETIRED
from parquet_trivalent_ring import dihedral_ball, transitions


FIVE = (3, 3, 3, 3)


def permits_pentagon(x, y):
    """Certify or exclude the strictly convex link for incoming fold cosines x,y.

    For intervals, False excludes the entire box and True accepts the entire
    box. Raise if a sign remains undecided.
    """
    u, v = (1, 0, 0), (0, 1, 0)
    half, sine = arb(1)/2, arb(3).sqrt()/2
    w = (half, sine*x, sine*(1-x*x).sqrt())
    z = (sine*y, half, sine*(1-y*y).sqrt())
    d = dot(w, z)
    # The middle unit ray m has m.w=m.z=1/2. Two 60-degree sides
    # cannot span a gap of 120 degrees or more in a strict pentagon.
    if d <= -half:
        return False
    if not (d > -half and d < 1):
        raise ArithmeticError("Undecided middle-ray distance")
    normal = cross(w, z)
    t = ((1-1/(2*(1+d))) / (1-d*d)).sqrt()
    # Of the two solutions, only +t gives det(w,m,z)<0, the same
    # orientation as det(u,w,v). All other rays must lie strictly on
    # that side of every oriented edge plane. The v-u plane then puts
    # w,m,z strictly above the seed; a slight tilt includes u,v in
    # the same open hemisphere. Gnomonic projection proves sufficiency.
    m = tuple((a+b)/(2*(1+d)) + t*c for a, b, c in zip(w, z, normal))
    rays = (u, w, m, z, v)
    decided = True
    for i in range(5):
        n = cross(rays[i], rays[(i+1) % 5])
        for offset in (2, 3, 4):
            det = dot(n, rays[(i+offset) % 5])
            if det >= 0:
                return False
            if not det < 0:
                decided = False
    if not decided:
        raise ArithmeticError("Undecided convexity determinant")
    return True


def five_valent_arm_joins():
    """List unordered arm joins at five-valent right corners; end labels come first."""
    with ctx.workprec(160):
        catalogue = get_catalogue(RETIRED)
        runs = transitions(12, 12, True, catalogue)
        assert all(following == [state[::-1]] for state, following in runs.items())
        arms = sorted(state for state in runs if catalogue.admits_edge(state[0], 3))
        fixed = {state: dihedral_ball(12, *state) for state in arms}
        joins = [(a, FIVE, b) for a, b in combinations_with_replacement(arms, 2)
                 if permits_pentagon(fixed[a], fixed[b])]

        # Entire free-arm interval fits in [-10/64,10/64]. Exclude every
        # cell, including pairs of independent free parameters on two arms.
        low, high = quad_domain(12, Q)
        assert REAL.lt(-REAL(5)/32, low) and REAL.lt(high, REAL(5)/32)
        cells = [arb(2*i+1, 1)/128 for i in range(-10, 10)]
        assert all(not permits_pentagon(x, y) for x, y in product(fixed.values(), cells))
        assert all(not permits_pentagon(x, y) for x, y in combinations_with_replacement(cells, 2))
        return joins


if __name__ == '__main__':
    print(json.dumps(five_valent_arm_joins(), indent=2))
