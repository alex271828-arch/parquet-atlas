"""Rim and base-shortening census for the (3,3,3) belt on N=(6,12,12)^3.

Direction indices increase in steps of 30 degrees. The base is missing the
odd directions 1,5,9, and the six T/Z letters read the even directions in
order, beginning at 0. The stabilizer of the missing directions has order six.
The exact whole-face census identifies the indexed choices with all 64 T/Z
patterns. Supporting planes and the mixed-rim link test give the same upper
rim directions as for the two decagons.

For the shortening lemma in parquet_eleven_333_layer.tex, every 120-degree
corner of N has two triangular-grid sides. Between consecutive 120-degree
corners, the two 150-degree corners each switch the boundary cell class
between grid and rectangle. Thus the even sides all carry grid cells; the
three positive odd sides carry rectangles. Inward translation by t*sin(60)
on even lines and t on odd lines follows a bisector at a 120-degree corner
and the grid/rectangle divider at a 150-degree corner. Consequently the same
nested-cell proof shortens all even lengths by one unit spoke and leaves
the odd lengths unchanged. Those three remaining odd directions are 120
degrees apart, so the shortened polygon has positive area even with six T's.
The core uses the entire face dictionary since it is an auxiliary polygon.
"""
import json

from parquet_unequal_decagon_layers import (
    FACE as UNEQUAL_DECAGON, RETIRED as PREVIOUSLY_RETIRED,
    canonical_face, layer_census as direction_layer_census, parse_include_retired,
)


FACE = (6, 12, 12) * 3
MISSING = frozenset((1, 5, 9))
BELT = ((3, 3, 3), (3, 6), (6, 3)) * 3
RETIRED = PREVIOUSLY_RETIRED | {canonical_face(UNEQUAL_DECAGON)}


def layer_census(*, retired=RETIRED, include_retired=False):
    return direction_layer_census(FACE, BELT, MISSING, retired, include_retired=include_retired)


if __name__ == '__main__':
    print(json.dumps(layer_census(include_retired=parse_include_retired()), indent=2))
