"""FE controls from elementary constructions, with no input archives."""

import unittest

from flint import ctx

from srp.filter import filter as driver
from srp.filter import panels, stars


def prism(n, anti):
    a = list(range(n))
    b = list(range(n, 2 * n))
    faces = [a, b[::-1]]
    for j in range(n):
        if anti:
            faces.extend([[a[j], a[j - 1], b[j]], [b[j - 1], b[j], a[j - 1]]])
        else:
            faces.append([a[j], a[j - 1], b[j - 1], b[j]])
    return faces


class EmptinessTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        driver.prewarm("FE")

    def test_feasible_controls(self):
        for n in range(3, 12):
            for anti in (False, True):
                with self.subTest(n=n, antiprism=anti):
                    faces = prism(n, anti)
                    if anti:
                        faces = [[3000 + 207 * v for v in f[::-1]] for f in faces[::-1]]
                    result = driver.evaluate_fe(faces)
                    self.assertEqual(result["reason"], "undecided", result)
                    self.assertFalse(result["excluded"])

    def test_coplanar(self):
        # Place a unit tetrahedron on one triangular face of a unit octahedron.
        # The three rim edges now join coplanar triangle pairs.
        faces = prism(3, True)
        a, b, c = faces.pop(0)
        faces += [[a, b, 6], [b, c, 6], [c, a, 6]]
        result = driver.evaluate_fe(faces)
        self.assertEqual(result["reason"], "undecided", result)
        self.assertFalse(result["excluded"])

    def test_truncated_cube(self):
        # Truncating one vertex of a cube leaves incompatible trivalent
        # prescriptions at the ends of each shortened edge.
        faces = [
            [9, 8, 1, 2, 3],
            [7, 6, 5, 4],
            [10, 9, 3, 7, 4],
            [1, 8, 10, 4, 5],
            [2, 1, 5, 6],
            [3, 2, 6, 7],
            [8, 9, 10],
        ]
        receipt = driver.evaluate_fe(faces)
        self.assertTrue(receipt["excluded"])
        self.assertEqual(set(receipt["routes"]), {"fragments"})
        self.assertTrue(driver.replay_fe(faces, receipt))
        self.assertFalse(driver.replay_fe(faces, dict(receipt, reason="changed")))
        self.assertFalse(driver.replay_fe(faces[::-1], receipt))

    def test_equal_projections(self):
        # Local proof in seven_star.tex. Omit every unneeded exterior sector.
        links = {
            18: ([17, 19, 28, 27], [5, 5, 3, 3]),
            27: ([17, 18, 28, 41, 35], [3, 3, 5, 3, 3]),
            28: ([18, 29, 36, 27], [5, 3, 5, 3]),
            36: ([28, 29, 38, 39], [3, 5, 3, 5]),
            38: ([32, 33, 39, 36], [3, 5, 3, 5]),
            39: ([36, 38, 40, 41], [3, 5, 3, 5]),
            41: ([27, 39, 40, 35], [5, 3, 5, 3]),
        }
        with ctx.workprec(120):
            report = stars.check_fragments(links)
            self.assertEqual(report["status"], "empty", report)
            self.assertIn("equal projections", [t["rule"][0] for t in report["trace"]])
            full = stars.ANY
            self.assertEqual(stars.equal_projections(("s", 3), ("s", 5), full[0]), full)

    def test_reflected_caps(self):
        # A square antiprism with a square pyramid on its upper face.
        # Label the caps 4,6, the hinged triangle tip 5 and the pyramid tip 8.
        from srp.filter.panels import endpoints, polygon

        x, y = polygon(3)[2]
        rule = (4, 6, 5, 8)
        plan = [
            ([0, 0, 0, 0, 0, 0], []),
            ([0, 1, 1, 1, 0, 0], []),
            ([0, 2, 1, 1, 1, 1], []),
            ([0, 3, 0, 0, 1, 1], []),
            ([1, 5, *endpoints(x), *endpoints(y)], []),
            ([3, 4, 0, 3, 5, 1, 1, 1, 1, 1, 0], []),
            ([3, 6, 1, 2, 5, 1, 1, 1, 1, 1, 0], []),
            ([3, 8, 4, 6, 5, 1, 1, 1, 0, 1, 1], []),
        ]
        self.assertIsNone(panels.cover("mirror", plan, rule))
        conflict = list(plan)
        conflict[2] = (plan[2][0], [(0, 1)])  # diagonal prescribed as unit
        self.assertEqual(panels.cover("mirror", conflict, rule)["chart_cells"], 2)
        self.assertIsNone(panels.cover("mirror", plan, rule))

    def test_shared_chart_state_and_budgets(self):
        # A unit-distance constraint between coincident seeds fails for every angle.
        bad = [([0, 0, 0.0, 0.0, 0.0, 0.0], []), ([1, 1, 0.0, 0.0, 0.0, 0.0], [(0, 1)])]
        good = [bad[0], ([1, 1, 1.0, 1.0, 0.0, 0.0], [(0, 1)])]
        first = panels.cover("panel", bad)
        self.assertEqual(first["chart_cells"], 2)
        self.assertIsNone(panels.cover("panel", bad, visit_limit=1))
        self.assertIsNone(panels.cover("panel", bad, cell_limit=1))
        self.assertIsNone(panels.cover("panel", good))
        self.assertEqual(panels.pin_domain(bad, (4, 4)), 0)
        self.assertEqual(panels.pin_domain(good, (4, 4)), panels.FULL_MASK)
        with self.assertRaises(ValueError):
            panels.cover("panel", [bad[1]])
        self.assertEqual(first, panels.cover("panel", bad))


if __name__ == "__main__":
    unittest.main()
