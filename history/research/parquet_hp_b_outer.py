"""Exclude the trivalent (6,3) 30-arm of H_p at its next two faces."""

from flint import ctx

from parquet_hp_outer import arm_spokes, ball, edge_possible, spokes
from parquet_hp_window import B, transfer, tri_cos


def certify():
    ctx.prec = 192
    entry = tri_cos(30, *B, True)
    thirty_at_three = None
    for m in (3, 4, 5):
        thirty, six = arm_spokes((B, (3,m,3)), entry, entry)
        # The two ends of this common edge both have angle 60. At the
        # 30, the next face is the 30--5 face, with angle 120 at the 30.
        end = edge_possible((3,3), m, 6, six[0], thirty[1], details=True)
        if m == 3:
            assert end == [((3,3,3), 3, 3), ((3,3,6,6), 3, 3)]
            thirty_at_three = thirty[0]
        else:
            assert end == []
    # Both possible 6--30 faces for m=3 require angle 60 on the
    # 30--5 face at the far end of the off-base spoke from the 30.
    # On its own outer-link test, this 30--5 face must instead be the
    # trapezoid whose word starts at the 30 and runs toward the 5.
    # Its angle at precisely that shared vertex is the last label, 6.
    five_state = (3,4,3)
    exit_fold = transfer(5, five_state, entry)
    five = spokes(5, five_state, ball(entry), ball(exit_fold))
    side = edge_possible((6,3), 3, 4, thirty_at_three, five[0], details=True)
    assert side == [((6,3,3,6), 3, 4)]
    return {"allowed_6_corner_middle_label": 3,
            "far_corner_label_required_by_6_30": 3,
            "far_corner_label_required_by_30_5": side[0][0][-1]}


if __name__ == "__main__":
    print(certify())
