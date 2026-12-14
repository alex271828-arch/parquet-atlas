"""Exact local belt census for the symmetric decagon D=(6,12^4)^2."""
import json
from itertools import combinations_with_replacement

from flint import ctx

from parquet_hp_outer import ball, neighbors
from parquet_hp_window import boundary_transfer, quad_domain, sine
from parquet_mixed_chains import REAL, Undecided, four_states, quad_step, tri_cos
from parquet_trivalent_ring import LABELS, stars, transitions


Q = (3, 3, 3)


def in_open(x, bounds):
    low, high = bounds
    return REAL.lt(low, x) and REAL.lt(x, high)


def compatible(state, x, y, bounds, *, seed=6):
    """At a seed corner, join fixed arm folds or free folds in bounds (None)."""
    if len(state) == 2:
        for arm, star in ((x, state), (y, state[::-1])):
            fold = tri_cos(seed, *star, True)
            if not (in_open(fold, bounds) if arm is None else fold == arm):
                return False
        return True
    if x is None and y is None:
        # Intersect the incoming ranges, then intersect the image (the
        # strict four-link transfer is decreasing) with the outgoing range.
        low, high = quad_domain(seed, state)
        left, right = bounds
        if REAL.gt(left, low):
            low = left
        if REAL.lt(right, high):
            high = right
        return (REAL.lt(low, high) and REAL.lt(boundary_transfer(seed, state, high), right)
                and REAL.lt(left, boundary_transfer(seed, state, low)))
    if x is None:
        return compatible(state[::-1], y, x, bounds, seed=seed)
    # Eliminate strict mismatches using outward enclosures before forming
    # high-degree algebraic extensions. Every undecided case is tested exactly.
    u = ball(x)
    try:
        image = quad_step(seed, state, (u, sine(u)), False)
        if image is None:
            return False
        if y is None:
            if image[0] < ball(bounds[0]) or image[0] > ball(bounds[1]):
                return False
        elif not image[0].overlaps(ball(y)):
            return False
    except Undecided:
        pass
    image = quad_step(seed, state, (x, sine(x)), True)
    return image is not None and (in_open(image[0], bounds) if y is None else image[0] == y)


def certify():
    with ctx.workprec(192):
        # At a trivalent 150-degree corner each of the other two sectors is
        # strictly below 150 degrees by defect. At either kind of seed corner
        # a fifth sector would give at least 120+4*60=360 degrees.
        assert four_states(12) == [Q]
        bounds = quad_domain(12, Q)
        links = transitions(12, 12, True)
        assert len(links) == 17 and all(next_states == [s[::-1]] for s, next_states in links.items())
        assert all(not in_open(tri_cos(12, *s, True), bounds)
                   for s in stars(12) if s[0] in neighbors(3))

        # Each of the four consecutive 12s has the same valence. A
        # trivalent arm reverses its state at each step. On a quadrivalent
        # arm the symmetric four-link transfer is its own inverse. In both
        # cases the two ends expose the same label and the same fold cosine.
        arms = tuple(links) + (Q,)
        folds = {a: tri_cos(12, *a, True) for a in links}
        folds[Q] = None
        # Any end sector at a trivalent 6 belongs to the same face as
        # the exposed sector of its arm. The uncapped face-word dictionary
        # therefore bounds both labels by 30. At a quadrivalent 6 each
        # sector is <120 degrees by defect, so its label is at most 5.
        assert set.union(*(neighbors(a[0]) for a in arms)) <= set(range(3, 31)) <= set(LABELS)
        states = stars(6) + four_states(6)
        joins = []
        for a, b in combinations_with_replacement(arms, 2):
            for state in states:
                if state[0] not in neighbors(a[0]) or state[-1] not in neighbors(b[0]):
                    continue
                if compatible(state, folds[a], folds[b], bounds):
                    joins.append((a, state, b))
    # Reversing a join interchanges its arms. Each surviving join already
    # equals its reverse and determines the state at the opposite 6.
    assert all(a == b and star == star[::-1] for a, star, b in joins)
    belts = {(star,) + (arm, arm[::-1])*2 for arm, star, _ in joins}
    assert {half[0] for half in belts} == {(4, 4), (5, 5), (3, 3, 3), (3, 4, 3), (3, 5, 3)}
    assert len(belts) == 5
    return {'face': (6, 12, 12, 12, 12)*2,
            'arm_types': len(arms), 'admissible_arm_joins': joins,
            'belts': [{'corner_states': half*2} for half in sorted(belts)]}


if __name__ == '__main__':
    print(json.dumps(certify(), indent=2))
