"""Synthetic fixtures only. No previously published census is needed."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import maps
import verify


def prism(n, anti=False):
    a = list(range(n))
    b = list(range(n, 2 * n))
    faces = [a, b[::-1]]
    for j in range(n):
        if anti:
            faces.extend([[a[j], a[j-1], b[j]], [b[j-1], b[j], a[j-1]]])
        else:
            faces.append([a[j], a[j-1], b[j-1], b[j]])
    return maps.canonical_record(faces, {"marked_face": max(map(len, faces))})


class VerifyTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)

    def write(self, n, rows, **summary):
        data = b"".join((json.dumps(row) + "\n").encode() for row in rows)
        (self.path / "candidates.jsonl").write_bytes(data)
        meta = dict(marked_face=n, candidates=len(rows), enumeration_exhausted=True)
        meta.update(summary)
        (self.path / "summary.json").write_text(json.dumps(meta))
        return sha256(data).hexdigest()

    def test_all_nine_passes(self):
        for n in range(3, 12):
            with self.subTest(n=n):
                h = self.write(n, [prism(n, anti=True)])
                result = verify.audit(self.path, n, deep=True)
                self.assertEqual(result["catalogue_sha256"], h)
                self.assertEqual(result["candidates"], 1)

    def test_parallel_order_and_duplicates(self):
        rows = [prism(5), prism(5, anti=True)]
        self.write(5, rows)
        serial = verify.audit(self.path, 5, deep=True)
        with patch.object(verify, "BLOCK", 1):
            self.assertEqual(serial, verify.audit(self.path, 5, workers=2, deep=True))
            self.write(5, rows + rows[:1])
            with self.assertRaisesRegex(ValueError, "duplicate candidate"):
                verify.audit(self.path, 5, workers=2)

    def test_relabeling_without_canonicalization(self):
        row = prism(5)
        for face in row["faces"]:
            face[:] = [1-v if v in (0, 1) else v for v in face]
        row["candidate_id"] = maps.identity(row["faces"])
        self.write(5, [row])
        verify.audit(self.path, 5)
        with self.assertRaisesRegex(ValueError, "noncanonical"):
            verify.audit(self.path, 5, deep=True)

    def test_even_pass_alphabet(self):
        for n in (8, 10):
            row = prism(n)
            row["faces"].append(list(range(n - 1)))
            with self.assertRaisesRegex(ValueError, "pass alphabet"):
                verify.record(json.dumps(row), n, False)

    def test_summary_and_row_errors(self):
        row = prism(5)
        for extra in (dict(candidates=2), dict(enumeration_exhausted=False),
                      dict(open_collars=1), dict(pass_number=6), dict(catalogue_sha256="")):
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                self.write(5, [row], **extra)
                verify.audit(self.path, 5)
        for bad in (dict(schema="wrong"), dict(vertex_count=1), dict(face_counts={}),
                    dict(candidate_id="bad"), dict(origin={"marked_face": 10})):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "candidate row 1"):
                self.write(5, [{**row, **bad}])
                verify.audit(self.path, 5)

    def test_invalid_orientation(self):
        row = prism(4)
        row["faces"][-1].reverse()
        row["candidate_id"] = maps.identity(row["faces"])
        with self.assertRaisesRegex(ValueError, "edge"):
            verify.record(json.dumps(row), 4, False)

    def test_zero_defect(self):
        # The two apices of the combinatorial hexagonal bipyramid have degree six.
        rim = list(range(6))
        faces = [[j, rim[j-1], 6] for j in rim] + [[rim[j-1], j, 7] for j in rim]
        row = maps.canonical_record(faces, {"marked_face": 3})
        with self.assertRaisesRegex(ValueError, "degree"):
            verify.record(json.dumps(row), 3, False)

    def test_cli_does_not_write_to_input(self):
        digest = self.write(7, [prism(7)])
        cmd = [sys.executable, "-B", str(ROOT / "verify.py"), "7", "--output",
               str(self.path), "--workers", "2", "--deep"]
        output = subprocess.check_output(cmd, text=True)
        self.assertEqual(json.loads(output)["catalogue_sha256"], digest)
        self.assertEqual(sorted(p.name for p in self.path.iterdir()), ["candidates.jsonl", "summary.json"])


if __name__ == "__main__":
    unittest.main()
