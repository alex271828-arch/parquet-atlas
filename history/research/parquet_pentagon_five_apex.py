"""Normal-triangle obstruction to every degree-five apex of P=(3,12,4,4,12)."""
from parquet_face_domains import get_catalogue
from parquet_hp_window import quad_domain
from parquet_mixed_chains import REAL, tri_cos
from parquet_pentagon_bounds import RETIRED, corner_states


def degree_five_apex():
    catalogue = get_catalogue(RETIRED)
    floor_states = corner_states(4)
    eaves = corner_states(12)
    # Read an eave from the roof toward the adjacent right corner.
    # An equiangular n-gon with 7 <= n <= 11 must bring its n sector
    # to that corner as well. Check every possible degree at that end.
    blocked = set()
    for n in range(7, 12):
        assert catalogue.neighbors(n) == {n}
        x = tri_cos(12, n, 3, True)
        for state in floor_states:
            if state[0] != n:
                continue
            if len(state) == 2:
                assert x != tri_cos(4, *state, True)
            else:
                assert state == (n, 3, 3)
                # The shared fold lands exactly on the flat boundary.
                assert x == quad_domain(4, state)[1]
        blocked.add((3, n))

    # For a terminal apex sector k, bound the cosine of the interior
    # roof dihedral from the adjacent eave's complete menu. In a free
    # eave even its closed lower endpoint satisfies the stated bound.
    for k in (3, 4, 5):
        for state in eaves:
            if state in blocked or not catalogue.admits_edge(k, state[0]):
                continue
            if len(state) == 2:
                lower = tri_cos(12, *state, True)
            else:
                assert state == (3, 3, 3)
                lower, _ = quad_domain(12, state)
            bound = -REAL(1)/3 if k == 3 else -REAL(2)/3
            assert REAL.gt(lower, bound)

    states = [s for s in corner_states(3) if len(s) == 4]
    assert len(states) == 9
    assert all(all(k in (3, 4, 5) for k in s) and s.count(3) >= 3 for s in states)
    # In the normal triangle, let z be the product of the half-angle
    # tangents of the exterior folds. A roof cosine x contributes a
    # squared tangent (1+x)/(1-x). Thus z > 1/2 for two 3-ends and
    # z > 1/sqrt(10) for a 3-end and a 4- or 5-end.
    # The included angle is 120 degrees. Area/2 = arg(1+z exp(i120°))
    # increases with z, equalling D/2 at sin(D/2)/sin(120°-D/2).
    # The thresholds for D=60 and 30 degrees are 1/2 and tan(15°).
    tan15 = 2 - REAL(3).sqrt()
    assert REAL.gt(1/REAL(10).sqrt(), tan15)
    # All-3 ends allow angular defect at most 60°. A 4- or 5-end
    # reduces it to at most 30°. The contained normal triangle has
    # strictly larger area in both cases.
    return {'raw_degree_five_apex_states': len(states),
            'blocked_roof_to_floor_eave_states': sorted(blocked),
            'degree_five_apex_belts': 0}
