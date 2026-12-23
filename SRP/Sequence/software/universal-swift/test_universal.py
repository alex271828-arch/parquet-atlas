"""End-to-end tests with face lists only. Run from software/universal-swift."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from itertools import combinations
from pathlib import Path

from test_hinges_universal import capped_antiprism

TOOL = Path(__file__).resolve().parent / "universal-swift"


class Command(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.inputs = self.folder / "inputs"
        self.inputs.mkdir()

    def command(self, *args, ok=True):
        result = subprocess.run(
            [TOOL, *args],
            text=True,
            capture_output=True,
            check=False,
            env=dict(os.environ, SWIFT_PYTHON=sys.executable),
        )
        if ok:
            self.assertEqual(
                result.returncode, 0, result.stdout[-500:] + result.stderr[-500:]
            )
        else:
            self.assertNotEqual(result.returncode, 0, result.stdout[-500:])
        return result

    def test_signed_one_repeated_witness(self):
        # Pass 4, row 37. Supply only face cycles, without a case or a proof schema.
        faces = [
            [0, 1, 2],
            [1, 0, 3],
            [2, 1, 4],
            [0, 2, 3],
            [1, 3, 5],
            [4, 1, 5],
            [2, 4, 6],
            [3, 2, 6, 7],
            [5, 3, 7],
            [4, 5, 8, 9],
            [6, 4, 9],
            [7, 6, 10],
            [5, 7, 8],
            [9, 8, 11],
            [6, 9, 10],
            [7, 10, 8],
            [11, 8, 10],
            [9, 11, 10],
        ]
        src = self.inputs / "faces.json"
        src.write_text(json.dumps(faces))
        dst = self.folder / "result.json"
        self.command(src, "--out", dst)
        r = json.loads(dst.read_bytes())
        self.assertEqual(r["engine_schema"], "swift-one-signed-interval-v1")
        self.assertEqual((r["status"], r["proper_count"]), ("COMPLETE", 3))
        self.assertEqual(
            [len(m["interior_vertices"]) for m in r["realizations"]], [0, 1, 1]
        )
        proof = r["certificate"]
        self.assertEqual(proof["coverage"]["terminals"], 24)
        self.assertEqual(proof["terminal_checks"], {"IMPROPER": 15, "ROOT": 9})
        self.command(src, "--replay", dst)

    def test_stream_round_trip_all_branches(self):
        tetrahedron = list(combinations(range(4), 3))
        octahedron = [[v, (v + 1) % 4, w] for v in range(4) for w in (4, 5)]
        for k, faces in enumerate(
            [tetrahedron, octahedron, capped_antiprism(4), capped_antiprism(5)]
        ):
            (self.inputs / f"{k}.json").write_text(json.dumps(faces))
        out = self.folder / "decisions"
        self.command(self.inputs, "--jobs", "2", "--out", out)
        for k in range(4):
            r = json.loads((out / f"{k}.json").read_bytes())
            self.assertEqual(r["k"], k)
            self.assertEqual(len(r["marking"]["seeds"]), k)
            self.assertEqual(r["unit_edge_length"], 1)
            self.assertTrue(r["global_search_complete"])
            self.assertEqual(r["proper_count"], len(r["realizations"]))
            self.assertTrue(r["proper_count"])
            counts = [len(x["interior_vertices"]) for x in r["realizations"]]
            self.assertEqual(counts, sorted(counts))
            self.assertTrue(
                all(
                    "coordinates" in x or "coordinate_boxes" in x
                    for x in r["realizations"]
                )
            )
        self.command(self.inputs, "--replay", out)
        # A preexisting output directory, a missing receipt and a modified
        # receipt must each prevent a successful run.
        self.command(self.inputs, "--out", out, ok=False)
        p = out / "1.json"
        altered = json.loads(p.read_bytes())
        altered["certificate"]["cover_sha256"] = "0" * 64
        p.write_text(json.dumps(altered))
        self.command(self.inputs / p.name, "--replay", p, ok=False)
        p.unlink()
        self.command(self.inputs, "--replay", out, ok=False)

    def test_label_order_jsonl_and_identity(self):
        faces = list(combinations([42, -3, "a", "z"], 3))
        row = self.folder / "maps.jsonl"
        data = {"case": "test", "faces": faces}
        row.write_text(
            json.dumps(dict(data, candidate_id="broken"))
            + "\n"
            + json.dumps(data)
            + "\n"
        )
        self.command(row, "--row", "1", ok=False)
        self.command(row, "--row", "3", ok=False)
        self.command(row, "--row", "0", ok=False)
        r = json.loads(self.command(row, "--row", "2").stdout)
        self.assertEqual(r["input_labels"], [-3, 42, "a", "z"])
        self.assertEqual(r["realizations"][0]["vertex_order"], [0, 1, 2, 3])
        self.assertEqual(r["proper_count"], 1)
        p = json.loads(self.command(row, "--row", "2", "--plan").stdout)
        self.assertEqual(p["marking"], r["marking"])
        self.assertNotIn("status", p)


if __name__ == "__main__":
    unittest.main()
