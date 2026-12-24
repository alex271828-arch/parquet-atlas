"""Exercise the exact embedding and closed-kernel checks independently of Swift's searches."""

import json
import unittest
from itertools import combinations
from random import Random

from flint import arb

from srp.exact.algebraic import A, det, dot
from srp.maps import Map
from srp.swift.geometry import (
    Geometry,
    _closed_kernel,
    _halfspaces,
    _Position,
    strict_center,
)
from srp.swift.hinges import Surface


def staircase(width):
    """Extrude a staircase of unit squares, leaving coplanar seams in place.

    The bottom row occupies [0,1], the middle [0,width], and the top
    [width-1,width]. For width >= 2 the two reentrant corners force
    width-1 <= x <= 1 and 1 <= y <= 2 in the kernel. No other face
    restricts it further except for the bounds 0 <= z <= 1.
    """
    cells = [(0, 0), (width - 1, 2)] + [(x, 1) for x in range(width)]
    faces, points = {}, {}
    for x, y in cells:
        vertices = []
        for z in range(2):
            for a, b in ((0, 0), (1, 0), (1, 1), (0, 1)):
                vertices.append(points.setdefault((x + a, y + b, z), len(points)))
        bottom, top = vertices[:4], vertices[4:]
        panels = [bottom[::-1], top]
        for i in range(4):
            j = (i + 1) % 4
            panels.append([bottom[i], bottom[j], top[j], top[i]])
        for panel in panels:
            # Interior squares occur twice.
            key = frozenset(panel)
            if key in faces:
                del faces[key]
            else:
                faces[key] = panel
    return list(faces.values()), list(points)


def has_vertex(rows):
    """Enumerate every independent triple of bounding planes by Cramer's rule.

    A bounded nonempty polytope has such a vertex even when it has empty
    interior. Keep the denominator to do all comparisons in the integers.
    """
    for cuts in combinations(rows, 3):
        x, y, z, offset = zip(*cuts)
        denominator = -det(x, y, z)
        if not denominator:
            continue
        numerators = det(offset, y, z), det(x, offset, z), det(x, y, offset)
        if all(denominator * (dot(r[:3], numerators) + denominator * r[3]) >= 0 for r in rows):
            return True
    return False


class ClosedKernel(unittest.TestCase):
    def test_coplanar_staircases(self):
        # Flat vertices exercise geometry directly, outside the positive-defect search.
        for width in range(1, 5):
            with self.subTest(width=width):
                faces, points = staircase(width)
                geometry = Geometry(Surface(Map.read(json.dumps(faces).encode())))
                exact = [tuple(map(A, p)) for p in points]
                balls = [tuple(map(arb, p)) for p in points]
                position = _Position(faces, exact, balls)
                self.assertTrue(position.embedded(faces, geometry.edges))
                if width >= 2:
                    self.assertIsNone(strict_center(faces, balls, 1))
                self.assertEqual(_closed_kernel(faces, exact, balls), width <= 2)
                self.assertEqual(geometry.submit(exact), width <= 2)

    def test_bounded_halfspaces(self):
        rng = Random(45)
        # Intersect the cube [-3,3]^3 with random integral halfspaces.
        cube = []
        for i in range(3):
            for sign in (1, -1):
                a = [0, 0, 0]
                a[i] = sign
                cube.append((*a, 3))
        for sample in range(300):
            with self.subTest(sample=sample):
                rows = list(cube)
                for _ in range(rng.randint(1, 10)):
                    rows.append(tuple(rng.randint(-2, 2) for _ in range(4)))
                rng.shuffle(rows)
                exact = [tuple(map(A, r)) for r in rows]
                point = _halfspaces(exact, 3)
                self.assertEqual(point is not None, has_vertex(rows))
                if point is not None:
                    for r in exact:
                        self.assertGreaterEqual((dot(r[:3], point) + r[3]).sign(), 0)


if __name__ == "__main__":
    unittest.main()
