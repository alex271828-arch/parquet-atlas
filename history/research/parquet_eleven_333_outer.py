"""Outer-link certificate for the (3,3,3) belt on the face (6,12^10).

The triangle/trapezoid decision on each shrinking side remains for the
rim and the metric tests. The tests below use the full face dictionary.
"""

from itertools import product

from flint import ctx

from parquet_eleven_quad import symmetric_six_cosine
from parquet_hp_outer import ball, edge_possible, neighbors, words
from parquet_mixed_chains import tri_cos, trig
from parquet_trivalent_ring import ANGLE, DEN, transitions


def certify():
    ctx.prec = 192
    triangle = (3, 3, 3)
    shrinking_trapezoid = (3, 3, 6, 6)
    expanding_trapezoid = (6, 6, 3, 3)

    # All spokes have the same dihedral. At a 12 the third angle is 150
    # degrees (spherical cosine law). At the exceptional 6 the symmetric
    # four-link expresses the cosine through the two basal sectors.
    spoke = tri_cos(3, 6, 12, True)
    x = symmetric_six_cosine(3)
    c3, s3 = trig(3, True)
    c6, s6 = trig(6, True)
    assert (c6*c3 + s6*s3*x - c3*c3)/(s3*s3) == spoke
    cosine = ball(spoke)

    # A 3--3 face has two possible words. The next angles supplied by its
    # two flanking faces at their off-base ends must each have label 3.
    # At the exceptional corner the flanking face starts with 3 instead of 6.
    possible_tips = [(triangle, 3, 3), (shrinking_trapezoid, 3, 3)]
    for left, right in ((6, 6), (3, 6), (6, 3)):
        assert edge_possible((3, 3), left, right, cosine, cosine,
                             details=True) == possible_tips
    assert [w for w in words(6, 6) if w[2] == w[-1] == 3] == [expanding_trapezoid]
    corner_words = {w for n in neighbors(3) for w in words(3, n)}
    assert [w for w in corner_words if w[1] == w[-1] == 3] == [triangle]

    # All outer edges lie in one horizontal plane. At an uncollapsed rim
    # vertex the lower sectors are 60 and 120 degrees. A collapsed
    # shrinking triangle gives three 60s. In either case they total pi.
    #
    # If P extends above the rim plane, the upper faces adjoining the
    # two consecutive rim edges are distinct. Otherwise their common
    # horizontal plane would support P there. Positive defect allows
    # exactly two upper sectors. Their total must strictly exceed the
    # horizontal angle: equality forces their shared ray onto the
    # shortest horizontal great circle, making the upper faces coplanar.
    # Each sector is below 120 degrees since its neighbor is >= 60.
    menus = {
        label: [s for s in product((3, 4, 5), repeat=2)
                if ANGLE[label] < ANGLE[s[0]] + ANGLE[s[1]] < DEN]
        for label in (6, 12)
    }
    assert menus == {6: [(3, 4), (3, 5), (4, 3), (5, 3)],
                     12: [(3, 5), (5, 3)]}
    # Viewed from the upper portion, the horizontal section acts as a
    # temporary base. Its single upper ray at each vertex gives exactly
    # the trivalent cosine law. Both endpoints of a horizontal edge need
    # one common dihedral and adjacent labels of a single allowed face.
    forward = transitions(12, 6, True)
    assert all(t not in forward[s] for s in menus[12] for t in menus[6])
    return {
        "adjacent_off_base_labels_at_each_3_3_panel": [3, 3],
        "forced_face_across_every_6_6_edge": expanding_trapezoid,
        "forced_corner_only_face": triangle,
        "possible_faces_across_each_3_3_edge": [triangle, shrinking_trapezoid],
        "nonhorizontal_upper_sector_pairs_by_rim_label": menus,
        "compatible_nonhorizontal_upper_transitions_on_12_6_edge": 0,
    }


if __name__ == "__main__":
    import json

    print(json.dumps(certify(), indent=2))
