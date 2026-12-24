"""Recovery tests on independent unit-edge models. No solver files needed."""

import unittest
from fractions import Fraction
from math import inf, nextafter, sqrt
from unittest.mock import patch

from srp.coordinates.boxes import (
    _bounds,
    _chords,
    _reduce,
    implicit_table,
    recognize_parameters,
    recover,
)
from srp.exact.algebraic import A


def _boxes(points):
    return [[[nextafter(x, -inf), nextafter(x, inf)] for x in row] for row in points]


def _pyramid():
    faces = [[0, 1, 2, 3], [1, 0, 4], [2, 1, 4], [3, 2, 4], [0, 3, 4]]
    points = [(0.5, 0, 0.5), (-0.5, 0, 0.5), (-0.5, 0, -0.5), (0.5, 0, -0.5), (0, sqrt(0.5), 0)]
    body = {
        "coordinate_boxes": _boxes(points),
        "reflections": [[1, 0, 3, 2, 4], [3, 2, 1, 0, 4]],
        "defining_equations": "Unit edges, square diagonals squared two, "
        "y[first vertex]=0 and the two listed reflections in x=0 and z=0",
    }
    return faces, body


def _tetrahedron(sign):
    faces = [[0, 1, 2], [1, 0, 3], [2, 1, 3], [0, 2, 3]]
    points = [
        (0, 0, 0),
        (0.5, sqrt(3) / 2, 0),
        (-0.5, sqrt(3) / 2, 0),
        (0, sqrt(3) / 3, sign * sqrt(2 / 3)),
    ]
    body = {
        "coordinate_boxes": _boxes(points),
        "reflections": [[0, 2, 1, 3]],
        "defining_equations": "Unit edges, square diagonals squared two. "
        "The listed reflection in x=0 fixes vertex 0 and swaps vertices 1 and 2. "
        "Vertex 0 is the origin. x[1]=1/2, y[1]>0 and z[1]=0.",
    }
    return faces, body


class BoxTests(unittest.TestCase):
    def test_chord_basis_includes_constant_terms(self):
        # The four sloping edges of this pyramid have identical polynomials.
        # Changing one squared length adds a nonzero constant to the span.
        faces, body = _pyramid()
        boxes = _bounds(body)
        chords = _chords(faces, 5)
        _, _, _, basis = _reduce(faces, body, boxes, chords)
        self.assertEqual(len(basis), 1)
        chords[0, 4] = 2
        with self.assertRaisesRegex(ValueError, "square system"):
            _reduce(faces, body, boxes, chords)

    def test_recognition_requires_both_membership_and_substitution(self):
        model = dict(
            parameters=["t0"], equations=["t0**2 - 2"], inner_center=["1"], inner_radius="1/2"
        )
        # One candidate lies in the box but misses the equation. The other
        # solves the equation but belongs to a different real embedding.
        for invalid in (A(1), -A(2).sqrt()):
            with patch("srp.coordinates.boxes._propose", return_value=invalid):
                self.assertIsNone(recognize_parameters(model))
        self.assertEqual(recognize_parameters(model), {"t0": A(2).sqrt()})

    def test_two_reflections_and_square(self):
        rows, model = recover(*_pyramid())
        self.assertEqual(rows[0], (A(1) / 2, A(0), A(1) / 2))
        self.assertEqual(rows[4], (A(0), A(2).sqrt() / 2, A(0)))
        self.assertEqual(model["equations"], ["t0**2 - 1/2"])

    def test_one_reflection_root_choice(self):
        for sign in (1, -1):
            rows, model = recover(*_tetrahedron(sign))
            self.assertEqual(rows[3], (A(0), A(3).sqrt() / 3, sign * A(6).sqrt() / 3))
            self.assertEqual(len(model["parameters"]), 3)

    def test_implicit_definition(self):
        with patch("srp.coordinates.boxes.recognize_parameters", return_value=None):
            rows, model = recover(*_pyramid())
        self.assertIsNone(rows)
        table = implicit_table(model)
        self.assertTrue(table["unit_edge"])
        self.assertEqual(table["quality"], "exact-implicit")
        self.assertEqual(table["vertices"][4]["coordinates"], ["0", "t0", "0"])
        (definition,) = table["constants"]
        t = Fraction(definition["center"][0])
        r = Fraction(definition["radius"])
        self.assertLess(0, t - r)
        self.assertLess((t - r) ** 2, Fraction(1, 2))
        self.assertLess(Fraction(1, 2), (t + r) ** 2)
        self.assertRaises(ValueError, implicit_table, dict(model, norm="1"))

    def test_wrong_label_interval(self):
        faces, body = _pyramid()
        body["coordinate_boxes"][0][0] = [0.4, 0.49]
        self.assertRaisesRegex(ValueError, "bounds", recover, faces, body)

    def test_reject_altered_frame(self):
        faces, body = _tetrahedron(1)
        body["defining_equations"] += " additional constraints"
        self.assertRaisesRegex(ValueError, "frame", recover, faces, body)
        faces, body = _pyramid()
        body["reflections"][0] = [1, 2, 3, 0, 4]
        self.assertRaisesRegex(ValueError, "involution", recover, faces, body)


if __name__ == "__main__":
    unittest.main()
