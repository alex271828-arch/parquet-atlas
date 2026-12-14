"""Exact exclusion of quadrivalent 12-corners in (6,12^10)."""

from parquet_hp_window import quad_domain
from parquet_mixed_chains import REAL, edge_admits, four_states, tri_cos, trig
from parquet_trivalent_ring import stars


def symmetric_six_cosine(middle):
    """Equal-fold cosine for a six-corner with other sectors (3,middle,3)."""
    minus_cosine, _ = trig(2*middle, True)
    return 1 + 4*minus_cosine/REAL(3).sqrt()


def certify_no_ten_quads():
    """In an eleven-gon belt at least one 12 must be trivalent."""
    q = (3, 3, 3)
    assert four_states(12) == [q]
    # The strict link transfer at a 12 equals its inverse, by reversal of
    # (3,3,3). Ten transfers identify the two dihedrals at the 6.
    lower, upper = quad_domain(12, q)
    root_three = REAL(3).sqrt()
    assert lower == 1 - 2 / root_three and upper == -lower

    # A trivalent 6 with equal folds needs equal incident labels by the
    # spherical triangle law. Edge compatibility with the 3s leaves only
    # 3,6,12,30 even for unbounded candidate labels. None works.
    assert not [a for a, b in stars(6) if a == b and edge_admits(a, 3)]

    # In degree four at a 6 each other angle is strictly below 120 degrees
    # by defect. Thus each has label at most 5 and the face-word test
    # forces a 3 at both ends of the state.
    candidates = [s for s in four_states(6)
                  if edge_admits(3, s[0]) and edge_admits(s[-1], 3)]
    assert candidates == [(3, m, 3) for m in (3, 4, 5)]

    # Choose the 6's basal unit rays (1/2, +/-sqrt(3)/2, 0). If the
    # two dihedrals have equal cosine x, the outer rays are mirror images.
    # Their y-coordinates are +/-sqrt(3)*(1-x)/4. Their Euclidean chord
    # length must equal 2*sin(alpha_m/2) = 2*cos(pi/m). Therefore
    # x = 1 - (4/sqrt(3))*cos(pi/m), decreasing with m. Already m=3
    # hits the excluded lower endpoint of the strictly convex 12-link.
    for _, m, _ in candidates:
        x = symmetric_six_cosine(m)
        assert x == lower if m == 3 else REAL.lt(x, lower)


def certify_trivalent_twelves():
    """All ten 12s are trivalent in every admissible belt."""
    certify_no_ten_quads()
    lower, upper = quad_domain(12, (3, 3, 3))
    # At a trivalent 12 the other labels are <=11 by positive defect.
    # The sector across from the adjoining quad's 3 must have label 3 or 6.
    candidates = [(a, b) for a, b in stars(12) if edge_admits(3, a)]
    assert candidates == [(3, b) for b in range(5, 12)] + [(6, 3)]
    for a, b in candidates:
        x = tri_cos(12, a, b, True)
        if (a, b) == (3, 5):
            assert REAL.gt(x, upper)
        elif (a, b) == (3, 6):
            assert x == lower
        elif (a, b) == (6, 3):
            assert x == upper
        else:
            assert REAL.lt(x, lower)
    # Thus adjacent 12s have equal valence. The whole ten-link chain is
    # either all trivalent or all quadrivalent; the latter has been excluded.


if __name__ == "__main__":
    certify_trivalent_twelves()
    print("Every local belt has ten trivalent 12-corners.")
