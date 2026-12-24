"""Known positive and negative cases for tiled caps."""

from math import sqrt
import unittest

import numpy as np
from shapely.geometry import Polygon

from cap_tilings import cap_tilings
from srp_cuts import _positive_curvature
from test_srp_cuts import cuts


class TilingTests(unittest.TestCase):
    def test_concave_cap_with_straight_rim_vertices(self):
        # Three unit squares, with the upper-right corner of the 2x2 square removed.
        xy = np.array([(0, 0), (1, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2), (0, 1)])
        disk = Polygon(xy)
        answer = (((0, 1, 4, 7), (1, 2, 3, 4), (4, 5, 6, 7)),)
        for indices in (tuple(range(8)), tuple(reversed(range(8)))):
            self.assertEqual(cap_tilings(indices, xy, disk, 1e-10), answer)

    def test_no_interior_vertices_on_cap(self):
        # A 2x2 square would require a new central vertex.
        xy = np.array([(0, 0), (1, 0), (2, 0), (2, 1), (2, 2), (1, 2), (0, 2), (0, 1)])
        self.assertEqual(cap_tilings(tuple(range(8)), xy, Polygon(xy), 1e-10), ())

    def test_zero_defect_on_one_side_rejects_cap(self):
        # At vertex 0 the cap contributes 120°; four exterior triangular
        # corners make the total 360°. Three such corners give positive defect.
        c = (0, 1, 2, 3)
        cap = [(0, 1, 2), (0, 2, 3)]
        faces = [(0, 1, 4), (0, 4, 5), (0, 5, 6), (0, 6, 3)]
        self.assertFalse(_positive_curvature(c, faces, ([0, 1, 2, 3], []), cap))
        self.assertTrue(_positive_curvature(c, faces, ([0, 1, 2], []), cap))

    def test_oblique_square_prism(self):
        h = 1 / sqrt(2)
        points = [(0, -.5, 0), (.5, 0, h), (-.5, 0, h), (1, -.5, 0),
                  (0, .5, 0), (-1, .5, 0), (-.5, 0, -h), (.5, 0, -h)]
        faces = [(0, 1, 2), (1, 0, 3), (2, 1, 4), (0, 2, 5, 6), (3, 0, 7),
                 (1, 3, 7, 4), (2, 4, 5), (6, 5, 4), (0, 6, 7), (4, 7, 6)]
        found = cuts(points, faces, sqrt(2) / 2)
        self.assertEqual([c["cycle"] for c in found], [[0, 1, 4, 6], [0, 2, 4, 7]])
        self.assertEqual(found[0]["cap_tilings"], [[[0, 1, 4], [0, 4, 6]]])
        self.assertEqual(found[1]["cap_tilings"], [[[0, 2, 4], [0, 4, 7]]])
        for c in found:
            for volume in c["volumes"]:
                self.assertAlmostEqual(volume, sqrt(2) / 4)


if __name__ == "__main__":
    unittest.main()
