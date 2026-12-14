"""Exact corner-belt census at (6,12^10). Run with Python 3.10 and python-flint."""

import json

from flint import ctx

from parquet_eleven_quad import certify_trivalent_twelves, symmetric_six_cosine
from parquet_mixed_chains import edge_admits, four_states, quad_step, tri_cos
from parquet_trivalent_ring import stars, totals, transitions


FACE = (6,) + (12,)*10


def certify():
    ctx.prec = 192
    certify_trivalent_twelves()
    # At any 12 the other two angles are strictly less than 150 degrees,
    # so the full trivalent menu is contained in labels 3 through 11.
    following = transitions(12, 12, True)
    assert len(following) == 17
    assert all(neighbors == [state[::-1]] for state, neighbors in following.items())

    # Ten alternations give identical cosines and expose the same sector
    # label toward the 6 at both ends. A spherical triangle with equal
    # basal angles has equal opposite sides. At the 6 their common sector
    # must be strictly between 60 and 120 degrees, giving labels 4 or 5.
    trivalent = [s for s in stars(6) if s[0] == s[1]]
    assert trivalent == [(4, 4), (5, 5)]
    # In degree four positive defect bounds each of the other three sectors
    # strictly below 120 degrees. Neither search requires a global label bound.
    quadrivalent = four_states(6)
    rings = set()
    for a, b in following:
        run = ((a, b), (b, a))*5
        x = tri_cos(12, a, b, True)
        for state in trivalent + quadrivalent:
            if not (edge_admits(state[0], a) and edge_admits(a, state[-1])):
                continue
            if len(state) == 2:
                if tri_cos(6, *state, True) != x:
                    continue
            else:
                # For a common exposed label a <= 11 the word dictionary
                # rules out asymmetric ends in the quadrivalent menu.
                assert state[0] == state[-1] == 3
                if symmetric_six_cosine(state[1]) != x:
                    continue
                result = quad_step(6, state, (x, (1-x*x).sqrt()), True)
                assert result is not None and result[0] == x
            rings.add((state,) + run)

    def reflect(ring):
        # The sole 6 is vertex zero. Reflection reverses order at each star.
        return tuple(ring[-i][::-1] for i in range(len(ring)))

    assert {reflect(ring) for ring in rings} == rings
    representatives = sorted({min(ring, reflect(ring)) for ring in rings},
                             key=lambda ring: (len(ring[0]), ring))
    counts = totals(len(rings), sum(r == reflect(r) for r in rings))
    assert len(representatives) == counts["up_to_reflection"]
    return {
        "face": FACE,
        "convention": "Local angle belts. Each state lists the other sectors from the incoming "
                      "to the outgoing marked edge. Adjacent corners admit a common face word "
                      "and equal interior dihedral angles on that edge.",
        "orbits": counts,
        "by_number_of_quadrivalent_vertices": {
            k: sum(sum(len(s) == 3 for s in ring) == k for ring in representatives)
            for k in range(len(FACE) + 1)
        },
        "belts": [{"corner_states": ring, "reflection_fixed": ring == reflect(ring)}
                  for ring in representatives],
    }


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))
