"""Physical cuts on explicit unit-edge meshes with known decompositions."""

from itertools import product
from math import sqrt
import unittest

from srp_cuts import enumerate_cuts


def cuts(points, faces, volume):
    # Rigidly move the mesh and reverse alternate face windings.
    vertices = [(y + 3, z - 7, x + 11) for x, y, z in points]
    shape = {"faces": [face if i % 2 else face[::-1] for i, face in enumerate(faces)]}
    record = {"coordinates": vertices, "volume": volume}
    return enumerate_cuts(shape, record, source_coordinates=True)


class CutTests(unittest.TestCase):
    def test_octahedron_has_three_equators(self):
        r = 1 / sqrt(2)
        points = [(r, 0, 0), (-r, 0, 0), (0, r, 0), (0, -r, 0), (0, 0, r), (0, 0, -r)]
        faces = list(product((0, 1), (2, 3), (4, 5)))
        found = cuts(points, faces, sqrt(2) / 3)
        self.assertEqual(
            [cut["cycle"] for cut in found], [[0, 2, 1, 3], [0, 4, 1, 5], [2, 4, 3, 5]]
        )
        for cut in found:
            self.assertEqual([len(side) for side in cut["sides"]], [4, 4])
            self.assertEqual(sorted(sum(cut["sides"], [])), list(range(8)))
            for volume, clearance in zip(cut["volumes"], cut["kernel_clearance"]):
                self.assertAlmostEqual(volume, sqrt(2) / 6)
                self.assertGreater(clearance, 0)

    def test_cube_and_direction_of_pyramidal_cap(self):
        base = [(0, 0), (1, 0), (1, 1), (0, 1)]
        points = [(x, y, z) for z in (0, 1) for x, y in base]
        collar = [[0, 1, 2, 3]] + [[i, (i + 1) % 4, 4 + (i + 1) % 4, 4 + i] for i in range(4)]
        self.assertEqual(cuts(points, collar + [[4, 5, 6, 7]], 1), [])

        faces = collar + [[4 + i, 4 + (i + 1) % 4, 8] for i in range(4)]
        h = 1 / sqrt(2)
        outward = cuts(points + [(0.5, 0.5, 1 + h)], faces, 1 + h / 3)
        self.assertEqual([cut["cycle"] for cut in outward], [[4, 5, 6, 7]])
        self.assertAlmostEqual(outward[0]["volumes"][0], 1)
        self.assertAlmostEqual(outward[0]["volumes"][1], h / 3)
        self.assertEqual(cuts(points + [(0.5, 0.5, 1 - h)], faces, 1 - h / 3), [])


if __name__ == "__main__":
    unittest.main()
