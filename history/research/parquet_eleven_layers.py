"""One-layer census for the (3,m,3) belts, m=4,5, on the face (6,12^10).

Run with Python 3.10, python-flint, and the middle label as an argument.
"""

import argparse
import json
from math import prod

from parquet_eleven_belts import FACE, certify as belt_census
from parquet_hp_outer import neighbors, words
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_trivalent_ring import totals


def assignment_counts(edge_domains, corner_domain):
    # Reflection fixes vertex 0, sending e_i to e_(10-i). The reflected
    # edge face starts at the other end of its marked edge. The corner-only
    # face keeps its root at vertex 0 and swaps its two outgoing rays.
    def flip(w):
        return (w[1], w[0], *w[:1:-1])

    assert len(edge_domains) == 11
    for i, domain in enumerate(edge_domains):
        assert {flip(w) for w in domain} == set(edge_domains[10-i])
    assert {(w[0], *w[:0:-1]) for w in corner_domain} == set(corner_domain)
    oriented = prod(map(len, edge_domains))*len(corner_domain)
    fixed = prod(map(len, edge_domains[:5]))*sum(flip(w) == w for w in edge_domains[5])
    fixed *= sum(w == (w[0], *w[:0:-1]) for w in corner_domain)
    return totals(oriented, fixed)


def census(middle):
    flank_names = {4: "equiangular octagon", 5: "equiangular decagon"}
    flank_name = flank_names[middle]
    flank = 2*middle
    flank_angle = 180 - 360//flank
    data = belt_census()
    states, = [row["corner_states"] for row in data["belts"]
               if row["corner_states"][0] == (3, middle, 3)]
    assert states == ((3, middle, 3),) + ((3, flank), (flank, 3))*5
    domains = [words(state[-1], states[(i+1) % len(states)][0])
               for i, state in enumerate(states)]
    triangle, trapezoid = (3, 3, 3), (3, 3, 6, 6)
    for i, domain in enumerate(domains):
        assert domain == ([(flank,)*flank] if i % 2 else [triangle, trapezoid])
    corners = sorted({w for n in neighbors(middle) for w in words(middle, n)})
    raw = assignment_counts(domains, corners)
    # The previous classifications of seeds containing 30 have no
    # eleven-gonal facets. This removes some corner-only words for m=5.
    residual_corners = [w for w in corners if 30 not in w]
    residual = raw if residual_corners == corners else assignment_counts(domains, residual_corners)

    # At v2 the spoke separates the panel's 60-degree sector from a
    # sector of the equiangular flank. The opposite sector belongs to the seed.
    spoke = tri_cos(3, flank, 12, True)
    c12, _ = trig(12, True)
    cf, sf = trig(flank, True)
    assert REAL.lt(c12, cf)
    # The triangle tip cannot fit a fourth sector, whose minimum is 60 degrees.
    assert 0 < 360 - (2*flank_angle + 60) < 60
    # The same spoke would have a different opposite sector at its tip.
    assert spoke != tri_cos(3, flank, flank, True)
    # The trapezoid tip has room for just one more sector, either 60 or
    # 90 degrees. The next label gives 108, and two sectors need at least 120.
    assert 90 < 360 - (120 + flank_angle) < 108
    c6, s6 = trig(6, True)
    gap_cosine = cf*c6 + sf*s6*spoke
    assert gap_cosine == c12 - cf and REAL.lt(gap_cosine, 0)
    return {
        "marked_face": FACE, "corner_states": states,
        "edge_face_domains": domains, "corner_only_face_at_vertex_0": corners,
        "raw_rooted_face_word_assignments": raw,
        "raw_after_retiring_faces_containing_30": residual,
        "outer_vertex_test": {
            "tested_edge_index": 2, "neighbor_edge_indices": [1, 3],
            "flanking_faces": [flank_name, flank_name],
            "triangle_tip_angles_degrees": [flank_angle, 60, flank_angle],
            "opposite_angles_at_ends_of_triangle_spoke_degrees": [150, flank_angle],
            "trapezoid_tip_known_angles_degrees": [flank_angle, 120],
            "trapezoid_tip_possible_missing_angles_degrees": [60, 90],
            "required_missing_angle_cosine": f"cos(150 degrees) - cos({flank_angle} degrees) < 0",
        },
        "extendible_one_layer_types_up_to_reflection": 0,
        "extendible_one_layer_types": [],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("middle", type=int, choices=(4, 5))
    print(json.dumps(census(parser.parse_args().middle), indent=2))
