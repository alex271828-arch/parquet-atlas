"""All-quadrivalent local belts on the octagon (6,6,12,12)^2.

quad_domain and boundary_transfer use exact real algebraic numbers. For a
strictly convex spherical four-link the outgoing fold cosine decreases
strictly with the incoming one. Reversing the sector order inverts this
map, so two copies of the same symmetric state cancel wherever defined.
"""

from itertools import product

from parquet_hp_window import boundary_transfer, quad_domain, transfer
from parquet_mixed_chains import REAL, edge_admits, four_states


FACE = (6, 6, 12, 12)*2
Q = (3, 3, 3)


def all_quadrivalent_rings():
    assert four_states(12) == [Q]
    lower, upper = quad_domain(12, Q)
    images = {}
    for state in four_states(6):
        # Read each 6 from its mixed 12--6 edge towards its 6--6 edge.
        if not edge_admits(3, state[0]):
            continue
        lo, hi = quad_domain(6, state)
        if REAL.gt(lower, lo):
            lo = lower
        if REAL.lt(upper, hi):
            hi = upper
        if REAL.lt(lo, hi):
            images[state] = (boundary_transfer(6, state, hi),
                             boundary_transfer(6, state, lo))
    states = tuple((3, m, 3) for m in (3, 4, 5))
    assert set(images) == set(states)
    # The three open images on the central 6--6 edge are strictly
    # disjoint. The two 6s of each pair must therefore use the same state.
    for higher, lower_state in zip(states, states[1:]):
        assert REAL.lt(images[lower_state][1], images[higher][0])

    # Conversely, zero is in every incoming mixed-edge domain. Each
    # equal pair returns zero after the second transfer, including Q,Q.
    for label, state in [(6, s) for s in states] + [(12, Q)]:
        lo, hi = quad_domain(label, state)
        assert REAL.lt(lo, 0) and REAL.gt(hi, 0)
        middle = transfer(label, state, REAL(0))
        assert transfer(label, state, middle) == 0
    return {(a,a,Q,Q,b,b,Q,Q) for a,b in product(states, repeat=2)}


if __name__ == '__main__':
    rows = all_quadrivalent_rings()
    # The half-turn exchanges the two 6--6 pairs and reversal preserves
    # their symmetric states. Orbits are unordered pairs of middle labels.
    representatives = {tuple(sorted((r[0][1], r[4][1]))) for r in rows}
    print(len(rows), 'indexed belts;', len(representatives), 'up to symmetry')
