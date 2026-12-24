"""Tests for exact regular-ring formulas using independent polar coordinates."""

import unittest

import sympy as sp

from srp.coordinates.arithmetic import constant_values, evaluate, symbols_for
from srp.coordinates.frames import Frame, apply_frame, present_ring
from srp.exact.algebraic import A, cosine, sine


def sample(n, antiprism):
    # Only the two bases are needed for this frame. Translate the centre,
    # cycle the Cartesian axes, and put the upper polygon first.
    q = cosine(1, n)
    radius = 1 / (2 * sine(1, n))
    h = (1 - 1 / (2 + 2 * q)).sqrt() if antiprism else A(1)
    faces = [list(range(n, 2 * n)), list(reversed(range(n)))]

    def point(r, i, z):
        return z + 3, r * cosine(i, n) - 1, r * sine(i, n) + 2

    rows = [point(radius, 2 * j + k * antiprism, k * h) for k in (0, 1) for j in range(n)]
    if not antiprism:
        rows += [
            point(radius * q + sign * A(2).sqrt() / 2, i, h / 2) for sign, i in ((1, 1), (-1, 5))
        ]
    return faces, rows


class RingTests(unittest.TestCase):
    def test_recurrence(self):
        for n, antiprism in ((7, False), (9, True), (11, False)):
            with self.subTest(n=n):
                faces, rows = sample(n, antiprism)
                table = present_ring(faces, rows)
                symbols = symbols_for(table)
                self.assertEqual(
                    set(symbols) & {"a", "b", "h"}, {"h"} if antiprism else {"a", "b"}
                )
                self.assertEqual(sum(c.get("kind") == "root" for c in table["constants"]), 1)
                constants = constant_values(table, symbols, exact=True)
                values = {
                    s: evaluate(sp.sympify(s, locals=symbols), constants, exact=True)
                    for v in table["vertices"]
                    for s in v["coordinates"]
                }
                placed = apply_frame(Frame.from_dict(table["frame"]), rows)
                for i, v in enumerate(table["vertices"]):
                    self.assertEqual(v["label"], i)
                    self.assertEqual(tuple(values[s] for s in v["coordinates"]), placed[i])

    def test_near_miss(self):
        faces, rows = sample(7, False)
        z, x, y = rows[-1]
        rows[-1] = z + A(1) / 2**60, x, y
        self.assertIsNone(present_ring(faces, rows))


if __name__ == "__main__":
    unittest.main()
