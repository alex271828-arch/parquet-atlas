"""Exercise count-vs-detail routing without waiting for a discovery in the census."""
import contextlib
import io
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from parquet_rim10_sweep import Progress, count_result, process_layer
from parquet_rim10_sweep_counts import layer_counts


class SweepRouting(unittest.TestCase):
    def test_count_and_exception(self):
        rim = (17,17,17)
        key,family = next(iter(sorted(layer_counts(rim).items())))
        base = {"input_sha256":"test", "rim":rim, "index":1, "layer_id":1,
                "strip_assignments":key[0], "bridge_words":key[1], "family":family}
        with tempfile.TemporaryDirectory() as folder:
            match = process_layer(base,folder)
            self.assertEqual(match["status"],"certified")
            self.assertFalse((Path(folder)/"exceptions").exists())
            # Force the exception route on a known map set. Production
            # targets are separately audited against the published census.
            altered = dict(base,family=dict(family,oriented=family["oriented"]-1))
            excess = process_layer(altered,folder)
            self.assertEqual(excess["status"],"needs_detail")
            detailed = process_layer(excess,folder)
            self.assertEqual(detailed["status"],"certified")
            self.assertEqual(detailed["detail"]["known_marked_types_found"],family["marked"])
            self.assertEqual(detailed["detail"]["new_pp_types"],[])
            deficit = count_result(dict(base,family=dict(family,oriented=family["oriented"]+1)),
                                   match["count_audit"])
            self.assertEqual(process_layer(deficit,folder)["status"],"audit_error")
            open_audit = dict(match["count_audit"],unresolved_boundaries=[{"reason":"open test branch"}])
            self.assertEqual(count_result(base,open_audit)["status"],"needs_detail")

    def test_local_progress(self):
        states = {"a":Counter(certified=3), "b":Counter(open=1), "c":Counter(pending=3)}
        display = io.StringIO()
        with contextlib.redirect_stderr(display):
            Progress(states,3,30,"2/2").show(True)
        self.assertIn("66.67% of assigned rims processed (2/3); 1 rims certified",display.getvalue())


if __name__ == "__main__":
    unittest.main()
