"""Enumerate all corner-angle belts of O=(3,30,30,6,6,30,5,30)."""

from itertools import product

from flint import ctx

from parquet_heptagon_belt import certify as check_shared_window, extensions
from parquet_mixed_chains import REAL, edge_admits


def certify():
    # v5,v6,v7,v0,v1 have labels 30,5,30,3,30 in both the octagon
    # and the heptagon's proved local window. Read the result for v0,v1.
    upright = (4, 4)
    _, through_v1 = check_shared_window()
    assert through_v1 == [(upright, upright)]
    ctx.prec = 192
    right = (REAL(0), REAL(1))
    assert list(extensions(30, upright, right)) == [(upright, right)]  # v2

    # Enter v3 from v2 and v4 from v5, in opposite traversal directions.
    # Each incoming wall starts at a 4, so its angle at the 6 is 4 or
    # 12 by the face dictionary. Every further sector is strictly below
    # 150 degrees by positive defect. No label cutoff is needed. Five
    # faces cannot meet at a 6 since 120 + 4*60 = 360 degrees.
    ends = list(extensions(6, upright, right))
    tilted = (-(REAL(2)/3).sqrt(), (REAL(1)/3).sqrt())
    assert ends == [(upright, right), ((4, 3, 3), tilted)]
    belts = []
    for (left, fold_left), (right_state, fold_right) in product(ends, repeat=2):
        if fold_left == fold_right and edge_admits(left[-1], right_state[-1]):
            belts.append((upright,)*3 + (left, right_state[::-1]) + (upright,)*3)
    assert len(belts) == 2
    return belts


if __name__ == "__main__":
    for belt in certify():
        print(belt)
