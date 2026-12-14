"""Checkpoint recovery and exact layer identity on a real decagonal control."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from parquet_rim10_family_models import known_counts
from parquet_rim10_search_disks import rim_case_outcomes
from parquet_rim10_sweep_detail import detail_layer


class DetailedLayerTest(unittest.TestCase):
    def test_interrupted_upgrade_and_bridge_key(self):
        rim = (17,17,17)
        key, disk, issue = next(rim_case_outcomes(rim))
        expected = known_counts(rim)[key]
        with tempfile.TemporaryDirectory() as folder:
            def run(limit=None):
                return detail_layer(folder, rim, 1, key, disk, issue, expected,
                                    input_sha256="control", node_limit=limit)

            partial = run(5)
            self.assertFalse(partial["exhausted"])
            self.assertTrue(partial["angular_audit"]["unresolved_boundaries"])
            with patch("parquet_rim10_sweep_detail.examine_map", side_effect=KeyboardInterrupt):
                with self.assertRaises(KeyboardInterrupt):
                    run()
            self.assertEqual(run(5), partial)

            full = run()
            self.assertTrue(full["exhausted"])
            self.assertEqual(full["known_marked_types_found"], 40)
            self.assertEqual(full["angular_audit"]["search"]["closed_leaves"], 64)
            self.assertEqual(full["new_pp_types"], [])
            with patch("parquet_rim10_sweep_detail._investigate", side_effect=AssertionError):
                self.assertEqual(run(), full)
            self.assertEqual(json.loads((Path(folder)/"detail.json").read_text()), full)
            with self.assertRaises(ValueError):
                detail_layer(folder, rim, 1, (key[0], ((),(),())), disk, issue, expected,
                             input_sha256="control")


if __name__ == "__main__":
    unittest.main()
