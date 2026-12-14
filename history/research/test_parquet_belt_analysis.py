"""Regression checks for the generic belt analysis, run with python3.10."""
import unittest
from unittest.mock import patch

from parquet_belt_analysis import DECAGON, RETIRED, analyze_document, decagon_belt
from parquet_nonagon_333_layers import layer_census as nonagon_layers
from parquet_trivalent_survey import move_pattern, relabel


class BeltAnalysisTests(unittest.TestCase):
    def test_decagon_local_exclusions(self):
        for key, before, after in [('343', 1352, 1352), ('353', 2052, 24)]:
            with self.subTest(key=key):
                row = analyze_document({'face': DECAGON, 'corner_states': decagon_belt(key),
                                        'excluded_face_words': sorted(RETIRED),
                                        'include_unrestricted_count': True})
                self.assertEqual(row['raw_before_exclusions']['up_to_symmetry'], before)
                self.assertEqual(row['raw_after_exclusions']['up_to_symmetry'], after)
                self.assertEqual([r['seed_edge_index'] for r in row['blocking_edges']], [2, 7])
                self.assertEqual((row['status'], row['closed_type_count']), ('excluded', 0))

    def test_existing_continuation_proof_under_reindexing(self):
        row = analyze_document({'seed': relabel(DECAGON, 3, -1),
                                'corner_states': move_pattern(decagon_belt('333'), 3, -1),
                                'excluded_face_words': sorted(RETIRED)})
        self.assertEqual(row['after_positive_lengths']['up_to_symmetry'], 24)
        self.assertEqual((row['status'], row['closed_type_count']), ('classified', 6))

    def test_closed_apex_and_open_layer(self):
        data = {'seed': [3]*3, 'corner_states': [[3, 3]]*3}
        row = analyze_document(data)
        self.assertEqual(row['verified_pyramid']['base_sides'], 3)
        self.assertEqual((row['status'], row['closed_type_count']), ('needs_continuation', None))
        only_triangles = analyze_document(dict(data, excluded_face_words=[(3, 3, 6, 6)]))
        self.assertEqual((only_triangles['status'], only_triangles['closed_type_count']),
                         ('classified', 1))

    def test_batch_distinguishes_open_folds_and_infeasible_stars(self):
        data = {'face': [4]*4, 'belts': [{'corner_states': [s]*4}
                                         for s in [(3, 3, 3), (3, 3, 3, 3), (4, 4, 4)]]}
        rows = analyze_document(data)['belts']
        self.assertEqual([(r['status'], r['closed_type_count']) for r in rows],
                         [('requires_fold_solver', None), ('requires_fold_solver', None),
                          ('excluded', 0)])

    def test_missing_face_support_stops_before_folds(self):
        data = {'seed': [3]*3, 'corner_states': [(4, 5), (30, 6), (3, 3)]}
        with patch('parquet_belt_analysis.layer_spokes', side_effect=AssertionError):
            row = analyze_document(data)
        self.assertIn((4, 12, 12, 4, 12, 12, 12, 12), row['excluded_face_words'])
        self.assertEqual(row['reason'], 'No admissible whole-face assignment.')
        self.assertNotIn('raw_before_exclusions', row)

    def test_nonagon_skips_forced_classified_caps(self):
        residual = nonagon_layers()
        self.assertEqual(residual['after_rim_word']['up_to_symmetry'], 3)
        self.assertEqual({r['pattern'] for r in residual['layers']}, {'TTTTTT', 'ZZZZZZ'})
        inclusive = {r['pattern']: r['rim_word']
                     for r in nonagon_layers(include_retired=True)['layers']}
        self.assertEqual(inclusive['TTZTTZ'], (6, 6, 12, 12)*2)
        self.assertEqual(inclusive['TZZTZZ'], ((6,) + (12,)*4)*2)


if __name__ == '__main__':
    unittest.main()
