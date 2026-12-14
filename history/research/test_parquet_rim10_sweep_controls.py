"""Compare sweep orientation counts with the four independent saved map searches."""
import json
import unittest
from pathlib import Path

from parquet_rim10_sweep_counts import layer_counts


OUTPUT = Path(__file__).resolve().parents[1] / "output"
CONTROLS = {
    "parquet-rim10-17-17-17-closures.json": 6,
    "parquet-rim10-17-18-17-closures.json": 8,
    "parquet-rim10-9-9-9-closures.json": 6,
    "parquet-rim10-33-20-24-selected-closures.json": 3,
}


class OrientedLayerControls(unittest.TestCase):
    def test_targets_for_23_saved_searches(self):
        symmetries = set()
        for name, number in CONTROLS.items():
            control = json.loads((OUTPUT / name).read_text())
            targets = layer_counts(tuple(control["rim"]))
            self.assertEqual(len(control["assignments"]), number)
            for layer in control["assignments"]:
                key = tuple(layer["strip_assignments"]), tuple(map(tuple, layer["bridge_words"]))
                with self.subTest(rim=control["rim"], layer=key):
                    self.assertEqual(layer["unresolved_boundaries"], [])
                    self.assertEqual(targets[key]["oriented"], layer["search"]["closed_leaves"])
                    self.assertEqual(targets[key]["marked"], layer["marked_maps"])
                    symmetries.add(targets[key]["symmetry"])
        self.assertEqual(symmetries, {"asymmetric_rim", "self_reflected_layer", "paired_layers"})


if __name__ == "__main__":
    unittest.main()
