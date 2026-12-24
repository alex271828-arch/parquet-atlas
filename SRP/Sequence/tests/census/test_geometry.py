"""Collar exclusions must survive replay and dihedral changes of frame."""

import unittest

from srp.census.disk import check_arcs, check_collar, replay_collar


class GeometryChecks(unittest.TestCase):
    def test_regular_prisms_and_antiprisms(self):
        for n in (3, 4, 5, 6, 8, 10):
            for word in ((n, 4, 4), (n, 3, 3, 3)):
                self.assertFalse(check_collar([word] * n)["excluded"], (n, word))

    def test_regular_icosahedral_star(self):
        # The icosahedron has degree five at every vertex of a triangular face.
        self.assertFalse(check_collar([(3, 3, 3, 3, 3)] * 3)["excluded"])

    def test_degree_five_obstruction(self):
        words = ((4, 3, 3), (4, 3, 3, 3), (4, 3, 3), (4, 3, 3, 3, 3))
        for hand in (words, tuple((w[0], *w[:0:-1]) for w in reversed(words))):
            for i in range(4):
                cycle = hand[i:] + hand[:i]
                result = check_collar(cycle)
                self.assertTrue(result["excluded"])
                self.assertEqual(result["reason"], "no_closed_phase_walk")
                self.assertTrue(replay_collar(cycle, result["certificate"]))

    def test_anchored_obstruction(self):
        cycle = ((5, 3, 3), (5, 3, 3), (5, 3, 3, 3), (5, 3, 3), (5, 3, 3, 3, 3))
        result = check_collar(cycle, quadrant_bins=0, gram_rounds=0)
        self.assertTrue(result["excluded"])
        self.assertTrue(replay_collar(cycle, result["certificate"]))

    def test_open_patch(self):
        # A triangle and a square prescribe contradictory angles between the
        # outer rays of two squares sharing edge (0,1).
        faces = [[0, 1, 2, 3], [1, 0, 4, 5], [0, 3, 4], [1, 5, 6, 2]]

        def check(faces):
            corners = {}
            for face in faces:
                for j, v in enumerate(face):
                    corners.setdefault(v, []).append(
                        (face[j - 1], face[(j + 1) % len(face)], len(face))
                    )
            return check_arcs(corners, 4)

        result = check(faces)
        self.assertTrue(result["excluded"])
        self.assertFalse(check(faces[:-1])["excluded"])
        self.assertFalse(check([face[::-1] for face in faces[1:]])["excluded"])

    def test_unsupported_input_is_retained(self):
        self.assertFalse(check_collar([(4, 3, 3)] * 3)["excluded"])
        self.assertFalse(check_collar([(4, 3, 3), (), (4, 3, 3), (4, 3, 3)])["excluded"])
        self.assertFalse(check_collar([(7, 4, 4)] * 7)["excluded"])


if __name__ == "__main__":
    unittest.main()
