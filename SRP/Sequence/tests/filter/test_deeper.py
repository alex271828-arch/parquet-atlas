"""Synthetic unit-edge maps, replay integrity and closed chart boundaries."""

import unittest
from unittest.mock import patch

from srp.filter import completion, symbolic
from srp.filter import filter as driver
from srp.filter.symbolic import run_chart


def prism(n):
    return [list(reversed(range(n))), list(range(n, 2 * n))] + [
        [i, j, n + j, n + i] for i in range(n) for j in [(i + 1) % n]
    ]


TETRA = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]


class DeeperTests(unittest.TestCase):
    def test_signed_chart_cover(self):
        faces = [
            [0, 1, 2],
            [1, 0, 3],
            [2, 1, 4],
            [0, 2, 5],
            [3, 0, 5],
            [1, 3, 4],
            [2, 4, 6],
            [5, 2, 6, 7],
            [3, 5, 8],
            [4, 3, 8, 9],
            [6, 4, 9],
            [7, 6, 8],
            [5, 7, 8],
            [9, 8, 6],
        ]
        result = symbolic.evaluate(faces)
        self.assertEqual(result["reason"], "symbolic_one_hinge_chart_exhausted")
        proof = result["certificate"]
        self.assertEqual(len(proof["charts"]), 2)
        self.assertTrue(driver.replay_fde(faces, proof))
        self.assertFalse(driver.replay_fde(faces, dict(proof, charts=[])))
        # The same partition has different work counts under the two schedules.
        # Both records must replay strictly, even for the diagnostic counter.
        self.assertEqual(proof["format"], "symbolic-single-hinge-taylor-v2")
        proof["charts"][0]["work"]["taylor_tightenings"] += 1
        self.assertFalse(driver.replay_fde(faces, proof))
        proof["format"] = "symbolic-single-hinge-taylor-v1"
        for chart, count in zip(proof["charts"], (4994, 5715)):
            chart["work"]["taylor_tightenings"] = count
        self.assertTrue(driver.replay_fde(faces, proof))
        proof["charts"][0]["work"]["taylor_tightenings"] += 1
        self.assertFalse(driver.replay_fde(faces, proof))

    def test_regular_faces_through_eleven(self):
        for n in range(3, 12):
            with self.subTest(n=n):
                result = driver.evaluate_fde(prism(n))
                self.assertFalse(result["excluded"], result)
                self.assertIn("symbolic_charts", result)

    def test_pyramidal_dent(self):
        # The unit cube with an inward square pyramid on top has an apex
        # at height 1-1/sqrt(2). Points near the bottom centre see all faces.
        faces = prism(4)
        faces[1:2] = [[4 + i, 4 + (i + 1) % 4, 8] for i in range(4)]
        for cycles in (TETRA, faces):
            result = driver.evaluate_fde(cycles)
            self.assertFalse(result["excluded"], result)
            self.assertNotEqual("arithmetic_inconclusive", result["reason"])

    def test_replay_and_input_binding(self):
        # Unit distances to corners 0,1,2 imply a unit distance to 3.
        # A second square makes that last pair a diagonal.
        faces = [[0, 1, 2, 3], [1, 0, 4], [2, 1, 4]]
        distances = completion.metric(faces)
        self.assertNotIn(3, distances[4])
        completion.augment(faces, distances)
        self.assertEqual(distances[4][3], completion.ONE)
        impossible = faces + [[4, 5, 3, 6]]
        result = driver.evaluate_fde(impossible)
        self.assertTrue(result["excluded"])
        proof = result["certificate"]
        self.assertEqual(proof["test"], "completed_metric")
        self.assertTrue(driver.replay_fde(impossible, proof))
        self.assertFalse(driver.replay_fde(TETRA, proof))
        self.assertFalse(driver.replay_fde(impossible, dict(proof, contradiction="")))
        self.assertFalse(driver.replay_fde(TETRA, None))

    def test_panel_replay(self):
        # The circumradius of a unit heptagon exceeds the prescribed
        # distance 1 to a pyramid apex. Test the chart checker in isolation.
        faces = [list(range(7))] + [[i, (i - 1) % 7, 7] for i in range(7)]
        result = driver.evaluate_fde(faces)
        self.assertEqual(result["reason"], "refined_panel_cover_exhausted")
        proof = result["certificate"]
        self.assertTrue(driver.replay_fde(faces, proof))
        self.assertFalse(driver.replay_fde(faces, dict(proof, chart_cells=0)))
        self.assertFalse(driver.replay_fde(faces[::-1], proof))

    def test_uncertainty_retains(self):
        self.assertEqual(completion.sqrt((-1, 0)), completion.ZERO)
        with self.assertRaises(ArithmeticError):
            completion.div(completion.ONE, (0, completion.S))
        with patch.object(completion, "cover", side_effect=ArithmeticError):
            result = driver.evaluate_fde(TETRA)
            self.assertFalse(result["excluded"])
            self.assertEqual(result["reason"], "arithmetic_inconclusive")

    def test_closed_charts_and_strict_inequalities(self):
        zero = "1 1 0\n0 0 0 0 0 0\n1\n"
        # cos(theta) = 0 occurs only at the endpoints on each chart.
        endpoint = "1 2 0\n0 0 0 0 0 0\n1 0 0 0 0 0\n1\n0 1 0 1\n"
        for chart in (0, 1):

            def pending(program):
                return run_chart(program, chart, 100, 100)["pending_cells"]

            self.assertEqual(pending(zero + "0 0 0 0\n"), 0)  # 0 > 0
            self.assertGreater(pending(zero + "0 2 0 0\n"), 0)  # 0 >= 0
            self.assertGreater(pending(endpoint), 0)

    def test_signed_heights_and_budgets(self):
        # Only the negative sign solves z = -1, z^2 = 1.
        signed = "1 3 1\n0 0 0 0 -1 -1\n0 0 0 0 1 1\n7 0 0 1 0 0\n2 1\n1\n1 1 0 2\n"
        self.assertGreater(run_chart(signed, 0, 100, 100)["pending_cells"], 0)
        self.assertGreater(run_chart(signed, 0, 100, 1)["pending_cells"], 0)
        self.assertGreater(run_chart(signed, 0, 1, 100)["pending_cells"], 0)
        impossible = signed.replace("-1 -1", "-2 -2")
        self.assertEqual(run_chart(impossible, 0, 100, 100)["pending_cells"], 0)

    def test_dependent_heights(self):
        # x² = r, y² = -x, (x - 1) + y = c. The first sign of x can fail
        # before x - 1 is needed. The second sign must supply it to the last test.
        for r, c, possible in [(1, -3, True), (1, -2, False), (0, -1, True), (-1, 0, False)]:
            with self.subTest(r=r, c=c):
                model = dict(
                    seed_edges=[(0, 1)],
                    nodes=[
                        ("int", 0),
                        ("int", 1),
                        ("int", r),
                        ("var", "x"),
                        ("-", 3, 1),
                        ("-", 0, 3),
                        ("var", "y"),
                        ("+", 4, 6),
                        ("int", c),
                    ],
                    heights=[dict(node=3, radicand=2), dict(node=6, radicand=5)],
                    closures=[],
                    assertions=[("=", 7, 8)],
                )
                program, _ = symbolic.compile_prefix(model, 2)
                self.assertEqual(run_chart(program, 0, 100, 100)["pending_cells"] > 0, possible)

    def test_interval_products_at_extremes(self):
        # On either side of zero the extreme products use different corners.
        # Underflow must enclose zero and overflow must remain inconclusive.
        for a, b, inside, outside in (
            ("-2 3", "-4 5", (-12, 15), (-13, 16)),
            ("-3 2", "-4 5", (-15, 12), (-16, 13)),
            ("1e-300 1e-300", "1e-300 1e-300", (0,), (1,)),
            ("1e300 1e300", "1e300 1e300", (0,), ()),
        ):
            for x in inside + outside:
                with self.subTest(a=a, b=b, x=x):
                    program = (
                        f"1 4 0\n0 0 0 0 {a}\n0 0 0 0 {b}\n5 0 1 0 0 0\n"
                        f"0 0 0 0 {x} {x}\n1\n0 1 2 3\n"
                    )
                    self.assertEqual(run_chart(program, 0, 8, 8)["pending_cells"] > 0, x in inside)

    def test_unbounded_gate_and_independent_contradiction(self):
        # Dividing by an interval containing zero gives no finite bound.
        gates = "1 3 0\n0 0 0 0 1 1\n0 0 0 0 0 1\n6 0 1 0 0 0\n"
        unknown = "0 1 2 0\n"
        impossible = "0 0 0 0\n"  # 1 > 1
        self.assertGreater(run_chart(gates + "1\n" + unknown, 0, 100, 100)["pending_cells"], 0)
        for tests in (unknown + impossible, impossible + unknown):
            self.assertEqual(run_chart(gates + "2\n" + tests, 0, 100, 100)["pending_cells"], 0)
        # A contradiction cannot excuse a malformed subsequent test.
        with self.assertRaises(ValueError):
            run_chart(gates + "2\n" + impossible + "0 1 3 0\n", 0, 100, 100)


if __name__ == "__main__":
    unittest.main()
