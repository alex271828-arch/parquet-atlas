"""Differential checks of the native Gram contractor on generated maps."""

import random
import unittest
from unittest.mock import patch

from srp.filter import filter as driver
from srp.filter import folds


def prism(n, anti=False):
    faces = [list(range(n))[::-1], list(range(n, 2 * n))]
    for i in range(n):
        j = (i + 1) % n
        if anti:
            faces.extend([[i, j, n + i], [n + i, j, n + j]])
        else:
            faces.append([i, j, n + j, n + i])
    return faces


def coplanar():
    # Add a regular tetrahedron to one face of an octahedron. The outward
    # dihedral has three coplanar seams, all kept as prescribed edges.
    faces = [[0, 2, 6], [2, 3, 6], [3, 0, 6]]
    for i in range(2, 6):
        j = 2 + (i - 1) % 4
        if i != 2:
            faces.append([0, i, j])
        faces.append([1, j, i])
    return faces


def truncated_cube():
    # Opposite dots on a new edge extending toward an old neighbour
    # would have to be both cos(pi/3) and cos(pi/2).
    return [
        [3, 2, 1, 0, 8],
        [4, 5, 6, 7],
        [9, 0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 8, 9, 4, 7],
        [8, 0, 9],
    ]


def same(faces):
    a = folds.check(faces)
    b = folds.reference(faces)
    if a != b:
        raise AssertionError((faces, a, b))
    return a


class StandardTests(unittest.TestCase):
    def test_native_all_sizes(self):
        driver.prewarm("F")
        randomizer = random.Random(4321)
        for n in range(3, 12):
            for anti in (True, False):
                faces = prism(n, anti)
                labels = list(range(2 * n))
                for _ in range(3):
                    randomizer.shuffle(labels)
                    faces = [[labels[v] for v in f[::-1]] for f in faces]
                    randomizer.shuffle(faces)
                    self.assertFalse(same(faces)["excluded"])

    def test_coplanar_seams(self):
        faces = coplanar()
        self.assertFalse(same(faces)["excluded"])
        self.assertFalse(driver.evaluate_f(faces)["excluded"])

    def test_closed_kernel_on_plane(self):
        # Test the kernel predicate in isolation. An oriented tetrahedral
        # complex flattened into z=0 forces z=0, with no positive margin.
        from srp.filter.certificates import S
        from srp.filter.placement import impossible_kernel

        faces = [[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]]
        points = {
            i: ((x * S, x * S), (y * S, y * S), (0, 0))
            for i, (x, y) in enumerate(((0, 0), (1, 0), (0, 1), (1, 1)))
        }
        self.assertFalse(impossible_kernel(faces, points))

    def test_bad_numeric_proposal(self):
        import numpy as np

        for failure in (np.linalg.LinAlgError("no solution"), ArithmeticError("unresolved")):
            with patch("numpy.linalg.lstsq", side_effect=failure):
                result = driver.test_f("linear", prism(4))
                self.assertFalse(result["excluded"])
                self.assertFalse(result["filtering_complete"])

    def test_invalid_multipliers_cannot_certify_placement(self):
        from srp.filter import placement
        from srp.filter.certificates import ZERO

        faces = [[0, 1, 2], [0, 3, 1], [1, 3, 2], [2, 3, 0]]
        points = {v: (ZERO, ZERO, ZERO) for v in range(4)}
        with patch.object(placement, "kernel_weights", return_value=[0, 1, -1, 0]):
            with self.assertRaisesRegex(ValueError, "visibility multipliers"):
                placement.impossible_kernel(faces, points)
        propagation = placement.AffinePropagation(faces)
        with patch.object(propagation.proposals, "coefficients", return_value=[(1, [1.5])]):
            with self.assertRaisesRegex(ValueError, "affine proposal"):
                propagation.propagate({0: points[0]})

    def test_incompatible_pins(self):
        faces = truncated_cube()
        self.assertTrue(same(faces)["excluded"])
        self.assertTrue(driver.evaluate_f(faces)["excluded"])

    def test_rank_needs_four_difference_vectors(self):
        # Three differences at a regular tetrahedron have nonzero determinant.
        # This cannot be used as a rank-four obstruction.
        from srp.filter.certificates import verify

        faces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]
        witness = dict(kind="spatial-rank", vertices=[0, 1, 2, 3], distances=[])
        self.assertFalse(verify(faces, witness))
        self.assertFalse(verify(faces, dict(witness, kind="unknown")))
        self.assertFalse(verify(faces, dict(witness, kind="psd-minor")))

    def test_orders(self):
        for order in driver.ORDERS.values():
            self.assertCountEqual(order, driver.TESTS)
        with patch.dict(driver.ORDERS, {5: ["gram"] * 8}):
            with self.assertRaises(ValueError):
                driver.evaluate_f(prism(5))
        for n in range(4, 12):
            self.assertFalse(driver.evaluate_f(prism(n))["excluded"])
