"""Synthetic unit-edge maps, replay integrity and closed chart boundaries."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import deeper
import chart_refinement
from metric_completion import augment, metric
from deeper_support import intervals as I
from symbolic_support.closure import run_chart


def prism(n):
    return [list(reversed(range(n))), list(range(n, 2*n))] + [
        [i,j,n+j,n+i] for i in range(n) for j in [(i+1)%n]]


TETRA = [[0,2,1], [0,1,3], [1,2,3], [2,0,3]]


class DeeperTests(unittest.TestCase):
    def test_regular_faces_through_eleven(self):
        for n in range(3,12):
            with self.subTest(n=n):
                result = deeper.evaluate(prism(n))
                self.assertFalse(result['excluded'], result)
                self.assertIn('symbolic_charts', result)

    def test_pyramidal_dent(self):
        # The unit cube with an inward square pyramid on top has an apex
        # at height 1-1/sqrt(2). Points near the bottom centre see all faces.
        faces = prism(4)
        faces[1:2] = [[4+i,4+(i+1)%4,8] for i in range(4)]
        for cycles in (TETRA, faces):
            result = deeper.evaluate(cycles)
            self.assertFalse(result['excluded'], result)
            self.assertNotEqual('arithmetic_inconclusive', result['reason'])

    def test_replay_and_input_binding(self):
        # Unit distances to corners 0,1,2 imply a unit distance to 3.
        # A second square makes that last pair a diagonal.
        faces = [[0,1,2,3], [1,0,4], [2,1,4]]
        distances = metric(faces)
        self.assertNotIn(3, distances[4])
        augment(faces, distances)
        self.assertEqual(distances[4][3], I.ONE)
        impossible = faces + [[4,5,3,6]]
        result = deeper.evaluate(impossible)
        self.assertTrue(result['excluded'])
        proof = result['certificate']
        self.assertEqual(proof['test'], 'completed_metric')
        self.assertTrue(deeper.replay(impossible, proof))
        self.assertFalse(deeper.replay(TETRA, proof))
        self.assertFalse(deeper.replay(impossible, dict(proof, contradiction='')))
        self.assertFalse(deeper.replay(TETRA, None))

    def test_panel_replay(self):
        # The circumradius of a unit heptagon exceeds the prescribed
        # distance 1 to a pyramid apex. Test the chart checker in isolation.
        faces = [list(range(7))] + [[i,(i-1)%7,7] for i in range(7)]
        result = deeper.evaluate(faces)
        self.assertEqual(result["reason"], "refined_panel_cover_exhausted")
        proof = result["certificate"]
        self.assertTrue(deeper.replay(faces, proof))
        self.assertFalse(deeper.replay(faces, dict(proof, chart_cells=0)))
        self.assertFalse(deeper.replay(faces[::-1], proof))

    def test_uncertainty_retains(self):
        self.assertEqual(I.sqrt((-1,0)), I.ZERO)
        with self.assertRaises(ArithmeticError):
            I.div(I.ONE, (0,I.S))
        with patch.object(chart_refinement, 'cover', side_effect=ArithmeticError):
            result = deeper.evaluate(TETRA)
            self.assertFalse(result['excluded'])
            self.assertEqual(result['reason'], 'arithmetic_inconclusive')

    def test_closed_charts_and_strict_inequalities(self):
        zero = '1 1 0\n0 0 0 0 0 0\n1\n'
        # cos(theta) = 0 occurs only at the endpoints on each chart.
        endpoint = '1 2 0\n0 0 0 0 0 0\n1 0 0 0 0 0\n1\n0 1 0 1\n'
        for chart in (0,1):
            def pending(program):
                return run_chart(program, chart, 100, 100)['pending_cells']
            self.assertEqual(pending(zero+'0 0 0 0\n'), 0)  # 0 > 0
            self.assertGreater(pending(zero+'0 2 0 0\n'), 0)  # 0 >= 0
            self.assertGreater(pending(endpoint), 0)

    def test_signed_heights_and_budgets(self):
        # Only the negative sign solves z = -1, z^2 = 1.
        signed = ('1 3 1\n0 0 0 0 -1 -1\n0 0 0 0 1 1\n7 0 0 1 0 0\n'
                  '2 1\n1\n1 1 0 2\n')
        self.assertGreater(run_chart(signed,0,100,100)['pending_cells'], 0)
        self.assertGreater(run_chart(signed,0,100,1)['pending_cells'], 0)
        self.assertGreater(run_chart(signed,0,1,100)['pending_cells'], 0)
        impossible = signed.replace('-1 -1','-2 -2')
        self.assertEqual(run_chart(impossible,0,100,100)['pending_cells'], 0)


if __name__ == '__main__':
    unittest.main()
