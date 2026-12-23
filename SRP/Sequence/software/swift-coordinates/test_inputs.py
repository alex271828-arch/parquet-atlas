"""Input contract tests. The fixtures exercise ordering and identity only."""

import json
import unittest
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from inputs import read_maps


class ReaderTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.inputs = self.root / "inputs"
        self.results = self.root / "results"
        self.inputs.mkdir()
        self.results.mkdir()
        self.f = self.inputs / "case.json"
        self.r = self.results / "case.json"
        self.export = self.root / "realizations.json"
        self.faces = [[3, 9, "a"], [3, "b", 9], [3, "a", "b"], [9, "b", "a"]]
        self.f.write_text(json.dumps(self.faces))
        cid = sha256(repr((-1, tuple(map(tuple, self.faces)))).encode()).hexdigest()
        self.spec = {
            "case": "case",
            "candidate_id": cid,
            "k": 0,
            "input_sha256": sha256(self.f.read_bytes()).hexdigest(),
        }
        self.map = dict(**self.spec, unit_edge_length=1)
        bodies = [
            {
                "id": i,
                "interior_vertices": inside,
                "vertex_order": [0, 1, 2, 3],
                "proper_embedding": True,
                "kernel_nonempty": True,
                "coordinates": [[str(i), "1", "2"]] * 4,
            }
            for i, inside in [(1, [2]), (3, []), (2, [3])]
        ]
        self.raw = dict(
            **self.map,
            schema="universal-swift-v1",
            input_labels=[3, 9, "a", "b"],
            status="COMPLETE",
            proper_count=3,
            global_search_complete=True,
            realizations=bodies,
        )
        self.r.write_text(json.dumps(self.raw))
        annotated = deepcopy(bodies[::-1])
        for body in annotated:
            body["swift_id"] = body.pop("id")
            body["identifier"] = "alpha.[1]." + str(body["swift_id"])
            body["to_atlas_labels"] = [0, 3, 2, 1]
        self.published = [dict(**self.map, faces=self.faces, realizations=annotated)]

    def test_raw_and_export_orders(self):
        (rec,) = read_maps(self.r)
        self.assertEqual(rec["input_labels"], [3, 9, "a", "b"])
        self.assertEqual(rec["faces"][0], [0, 1, 2])
        self.assertEqual([b["id"] for b in rec["realizations"]], [3, 1, 2])
        self.assertNotIn("atlas_id", rec["realizations"][0])
        self.export.write_text(json.dumps(self.published))
        (self.root / "manifest.json").write_text(json.dumps([self.spec]))
        (merged,) = read_maps(self.root)
        self.assertEqual([b["id"] for b in merged["realizations"]], [3, 2, 1])
        self.assertEqual(merged["realizations"][0]["atlas_id"], "alpha.[1].3")
        self.assertEqual(list(read_maps(self.results)), [merged])
        self.assertEqual(list(read_maps(self.r)), [merged])
        self.assertEqual(list(read_maps(self.export)), [merged])
        self.f.unlink()
        self.inputs.rmdir()
        self.assertEqual(list(read_maps(self.export)), [merged])
        with self.assertRaisesRegex(ValueError, "--inputs"):
            list(read_maps(self.r))

    def test_empty_and_unresolved(self):
        self.r.write_text(
            json.dumps(dict(self.raw, status="EMPTY", realizations=[], proper_count=0))
        )
        (rec,) = read_maps(self.r)
        self.assertEqual(rec["status"], "EMPTY")
        self.assertEqual(rec["realizations"], [])
        for status in ("OPEN", "ERROR"):
            self.r.write_text(
                json.dumps(
                    dict(
                        self.raw,
                        status=status,
                        realizations=[],
                        proper_count=None,
                        global_search_complete=False,
                    )
                )
            )
            with self.assertRaisesRegex(ValueError, status):
                list(read_maps(self.r))

    def test_original_input_hash_and_row(self):
        catalogue = self.root / "3FDE.jsonl"
        catalogue.write_bytes(self.f.read_bytes() + b"\n")
        (rec,) = read_maps(self.r, inputs=catalogue)
        self.assertEqual(rec["case"], "case")
        self.f.write_text(json.dumps(self.faces, indent=2))
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            list(read_maps(self.root))
        self.f.write_text(json.dumps(self.faces[::-1]))
        with self.assertRaisesRegex(ValueError, "candidate_id"):
            list(read_maps(self.root))

    def test_bad_records(self):
        for invalid in (
            {"proper_count": 5},
            {"unit_edge_length": 2},
            {"global_search_complete": False},
            {"input_labels": [9, 3, "a", "b"]},
        ):
            self.r.write_text(json.dumps(dict(self.raw, **invalid)))
            with self.assertRaises(ValueError):
                list(read_maps(self.r))
        for invalid in (
            {"id": 2},
            {"interior_vertices": [1, 1]},
            {"vertex_order": [3, 2, 1, 0]},
            {"coordinates": []},
            {"proper_embedding": False},
            {"kernel_nonempty": False},
        ):
            bad = deepcopy(self.raw)
            bad["realizations"][0].update(invalid)
            self.r.write_text(json.dumps(bad))
            with self.assertRaises(ValueError):
                list(read_maps(self.r))

    def test_stale_metadata(self):
        self.published[0]["realizations"][0]["coordinates"][0][0] = "5"
        self.export.write_text(json.dumps(self.published))
        for src in (self.root, self.r, self.export):
            with self.assertRaisesRegex(ValueError, "differs from Swift"):
                list(read_maps(src))

    def test_atlas_mapping_checks_ties(self):
        self.export.write_text(json.dumps(self.published))
        rows = ["candidate_id,swift_id,atlas_id,swift_to_atlas,interior_count,atlas_position"]
        for i, b in enumerate(self.published[0]["realizations"]):
            rows.append(
                f"{self.spec['candidate_id']},{b['swift_id']},{b['identifier']},"
                f'"[0,3,2,1]",{len(b["interior_vertices"])},{i + 1}'
            )
        (self.root / "comparison.csv").write_text("\n".join(rows))
        self.assertEqual(len(list(read_maps(self.root))), 1)
        self.published[0]["realizations"].reverse()
        self.export.write_text(json.dumps(self.published))
        with self.assertRaisesRegex(ValueError, "comparison.csv"):
            list(read_maps(self.root))

    def test_missing_and_duplicate_candidates(self):
        (self.root / "manifest.json").write_text(
            json.dumps([self.spec, dict(self.spec, candidate_id="wrong")])
        )
        with self.assertRaisesRegex(ValueError, "manifest"):
            list(read_maps(self.root))
        (self.root / "manifest.json").unlink()
        (self.results / "second.json").write_bytes(self.r.read_bytes())
        with self.assertRaisesRegex(ValueError, "Duplicate candidate_id"):
            list(read_maps(self.root))


if __name__ == "__main__":
    unittest.main()
