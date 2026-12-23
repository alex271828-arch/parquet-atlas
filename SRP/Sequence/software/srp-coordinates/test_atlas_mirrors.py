"""Reflection pairing with incomplete catalogues and existing mirror hints."""
import unittest

import numpy as np

from atlas_mirrors import add_mirror_identifiers


class AtlasMirrorTests(unittest.TestCase):
    def test_reflected_pair_and_singletons(self):
        def body(identifier, points, chiral):
            return {"identifier": identifier, "symmetry": {"chiral": chiral},
                    "exact_coordinate_display": {"numeric_vertices": points}}

        points = np.array([[0, 0, 0], [1, 0, 0], [0, 2, 0], [0, 0, 3]])
        right = body("right", points, True)
        left = body("left", points * [-1, 1, 1] + [4, -2, 5], True)
        regular = body("regular", [[1, 1, 1], [-1, -1, 1], [-1, 1, -1], [1, -1, -1]], False)
        atlas = {"shapes": [{"faces": [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]],
                             "realizations": [right, regular]}]}
        add_mirror_identifiers(atlas)
        self.assertNotIn("mirror_identifier", right)
        self.assertNotIn("mirror_identifier", regular)

        atlas["shapes"][0]["realizations"].append(left)
        right["mirror_identifier"] = "regular"
        with self.assertRaisesRegex(ValueError, "Recorded mirror partner"):
            add_mirror_identifiers(atlas)
        self.assertNotIn("mirror_identifier", left)
        right["mirror_identifier"] = "left"
        add_mirror_identifiers(atlas)
        self.assertEqual(left["mirror_identifier"], "right")
        self.assertEqual(right["mirror_identifier"], "left")
        self.assertNotIn("mirror_identifier", regular)
