"""Exercise the Filter journal and CLI on a self-contained miniature Census."""

import json
import os
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from argparse import Namespace
from collections import Counter
from contextlib import closing, redirect_stdout
from hashlib import sha256
from io import StringIO
from itertools import count
from pathlib import Path
from unittest.mock import patch

from srp.filter import filter as pipeline
from srp.filter import journal

ROOT = Path(__file__).resolve().parents[2]

# Oriented dual breadth-first face lists. The middle map is a cube with one
# corner cut off. The opposite angle pins on edge 0-3 are 60 and 90 degrees.
PYRAMID = [[0, 1, 2], [1, 0, 3], [2, 1, 3, 4, 5], [0, 2, 5], [3, 0, 4], [5, 4, 0]]
CUT_CUBE = [
    [0, 1, 2],
    [1, 0, 3, 4, 5],
    [2, 1, 5, 6, 7],
    [0, 2, 7, 8, 3],
    [4, 3, 8, 9],
    [5, 4, 9, 6],
    [7, 6, 9, 8],
]
PRISM = [
    [0, 1, 2, 3],
    [1, 0, 4, 5],
    [2, 1, 5, 6, 7],
    [3, 2, 7, 8],
    [0, 3, 8, 9, 4],
    [5, 4, 9, 6],
    [7, 6, 9, 8],
]


def candidate(faces):
    key = sha256(repr((-1, tuple(map(tuple, faces)))).encode("ascii")).hexdigest()
    return dict(
        schema="srp-closed-candidate-v1",
        candidate_id=key,
        origin=dict(marked_face=max(map(len, faces))),
        faces=faces,
        vertex_count=len({v for f in faces for v in f}),
        edge_count=sum(map(len, faces)) // 2,
        face_count=len(faces),
        face_counts={str(k): v for k, v in Counter(map(len, faces)).items()},
    )


class PipelineTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name) / "census"
        self.out = Path(tmp.name) / "filter"
        self.journal = self.out / "filter.sqlite"
        self.source = self.root / "pass-05" / "candidates.jsonl"
        self.receipt = self.root / "receipts" / "pass-05.json"
        self.source.parent.mkdir(parents=True)
        self.receipt.parent.mkdir()
        self.rows = list(map(candidate, (PYRAMID, CUT_CUBE, PRISM)))
        self.source.write_bytes(b"".join((json.dumps(r) + "\n").encode() for r in self.rows))
        (self.root / "run.json").write_text(
            json.dumps(dict(version="2.0", run_id="fixture", plan=[5]))
        )
        meta = dict(
            pass_number=5,
            candidates=len(self.rows),
            enumeration_exhausted=True,
            catalogue_sha256=sha256(self.source.read_bytes()).hexdigest(),
        )
        summary = self.source.with_name("summary.json")
        summary.write_text(json.dumps(meta))
        self.receipt.write_text(
            json.dumps(
                dict(
                    run_id="fixture",
                    stage=5,
                    report=dict(meta, topology=True, unique_ids=True),
                    evidence={"summary.json": sha256(summary.read_bytes()).hexdigest()},
                )
            )
        )

    def cli(self, *options, success=True, stdlib=False):
        command = [
            sys.executable,
            *(["-E", "-S"] if stdlib else []),
            "-B",
            str(ROOT / "filter"),
            "5",
            "--input",
            str(self.root),
            "--output",
            str(self.out),
            "--workers",
            "2",
            *options,
        ]
        result = subprocess.run(
            command,
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0 if success else 1, result.stdout + result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        return result

    def test_status_verification_and_integer_replay_without_packages(self):
        self.cli("--through", "F")
        self.cli("--status", stdlib=True)
        self.cli("--verify", stdlib=True)
        self.cli("--replay", self.rows[1]["candidate_id"], stdlib=True)
        blocked = self.cli("--resume", stdlib=True, success=False)
        self.assertIn("FE requires python-flint", blocked.stderr)
        with closing(sqlite3.connect(self.journal)) as db:
            runtime = journal.settings(db)["runtime"]
            self.assertEqual(set(runtime), {"F"})
            self.assertNotIn("python-flint", runtime["F"])
            self.assertNotIn("flint", runtime["F"])
        self.cli("--resume")
        self.cli("--verify", stdlib=True)
        with closing(sqlite3.connect(self.journal)) as db:
            runtime = journal.settings(db)["runtime"]
            self.assertEqual(set(runtime), {"F", "FE", "FDE"})
            for stage in ("FE", "FDE"):
                self.assertIn("flint", runtime[stage])
                self.assertTrue({"numpy", "scipy", "clarabel"}.isdisjoint(runtime[stage]))

    def test_census_binding(self):
        raw = self.receipt.read_bytes()
        self.receipt.unlink()
        self.cli(success=False)
        receipt = json.loads(raw)
        receipt["report"]["topology"] = False
        self.receipt.write_text(json.dumps(receipt))
        self.cli(success=False)
        self.receipt.write_bytes(raw)
        self.source.write_bytes(self.source.read_bytes() + b"\n")
        self.cli(success=False)
        self.assertFalse(self.journal.exists())

    def test_out_of_order_interrupt_and_resume(self):
        # Deliver only the middle batch, advancing the commit clock without sleeps.
        def interrupted(function, tasks, workers):
            yield function(list(tasks)[1])
            raise KeyboardInterrupt

        args = Namespace(
            n=5,
            input=self.root,
            output=self.out,
            workers=1,
            status=False,
            through="F",
            resume=False,
            verify=False,
            replay=None,
        )
        clock = Namespace(monotonic=count(0, 2).__next__)
        with patch.dict(journal.CHUNK, F=1), redirect_stdout(StringIO()):
            with patch.object(journal, "time", clock), patch.object(journal, "jobs", interrupted):
                with self.assertRaises(KeyboardInterrupt):
                    pipeline.run(args)
            self.assertFalse((self.out / "5F.jsonl").exists())
            with closing(sqlite3.connect(self.journal)) as db:
                self.assertEqual(
                    db.execute("SELECT ordinal,excluded FROM decisions").fetchall(), [(2, 1)]
                )
                self.assertEqual(db.execute("SELECT done,sha FROM stages").fetchall(), [(1, None)])
            args.resume = True
            wrong_runtime = dict(pipeline.runtime("F"), scipy="different")
            with patch.object(pipeline, "runtime", return_value=wrong_runtime):
                with self.assertRaisesRegex(ValueError, "Runtime mismatch for F"):
                    pipeline.run(args)
            with patch.object(journal, "process", wraps=journal.process) as process:
                pipeline.run(args)
                self.assertEqual([call.args[0][2] for call in process.call_args_list], [1, 3])

        summary = self.out / "summary.json"
        self.assertFalse(json.loads(summary.read_bytes())["complete"])
        self.cli("--verify")
        report = self.out / "5F.json"
        original = json.loads(report.read_bytes())
        report.unlink()  # Crash between recording the stage digest and saving its report.
        self.cli("--verify", success=False)
        self.cli("--resume")
        self.assertEqual(json.loads(report.read_bytes()), original)
        info = json.loads(summary.read_bytes())
        self.assertTrue(info["complete"])
        expected = [self.rows[0].copy(), self.rows[2].copy()]
        for stage in ("F", "FE", "FDE"):
            label = "5" + stage
            for index, row in enumerate(expected, 1):
                row[label] = label + str(index)
            data = (self.out / (label + ".jsonl")).read_bytes()
            self.assertEqual(list(map(json.loads, data.splitlines())), expected)
            self.assertEqual(info["stages"][stage]["sha256"], sha256(data).hexdigest())
        self.cli("--verify")
        self.cli("--replay", "all")
        self.cli("--replay", self.rows[1]["candidate_id"])
        self.cli("--replay", self.rows[0]["candidate_id"], success=False)

    def test_audit_detects_tampering(self):
        self.cli("--through", "F")
        self.cli("--verify")
        summary = self.out / "summary.json"
        report = self.out / "5F.json"
        data = self.out / "5F.jsonl"
        for path, changed in (
            (summary, None),
            (summary, json.dumps(dict(json.loads(summary.read_bytes()), complete=True)).encode()),
            (report, json.dumps(dict(json.loads(report.read_bytes()), reasons={})).encode()),
            (data, b"".join(reversed(data.read_bytes().splitlines(keepends=True)))),
        ):
            with self.subTest(file=path.name, missing=changed is None):
                original = path.read_bytes()
                if changed is None:
                    path.unlink()
                else:
                    path.write_bytes(changed)
                self.cli("--verify", success=False)
                path.write_bytes(original)
        # Keep the verdict unchanged. Its evidence digest must still detect an edit.
        with closing(sqlite3.connect(self.journal)) as db, db:
            (blob,) = db.execute("SELECT proof FROM decisions WHERE excluded=1").fetchone()
            verdict = journal.unpack(blob)
            self.assertEqual(verdict["stage"], "gram")
            verdict["check"]["excluded"] = False
            db.execute("UPDATE decisions SET proof=? WHERE excluded=1", (journal.pack(verdict),))
        self.cli("--verify", success=False)


class AllPassesTests(unittest.TestCase):
    """Use one known positive example in each pass and check the aggregate binding."""

    def test_run_and_audit(self):
        from srp.filter.filter import PASSES

        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "census"
            destination = Path(tmp) / "selection"
            (source / "receipts").mkdir(parents=True)
            manifest = dict(
                version="2.0", run_id="nine-maps", plan=[*PASSES[:3], "ambient", *PASSES[3:]]
            )
            (source / "run.json").write_text(json.dumps(manifest))
            receipts = {}
            for n in PASSES:
                part = f"pass-{n:02}"
                folder = source / part
                folder.mkdir()
                if n == 3:
                    faces = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]
                else:
                    faces = [list(range(n))[::-1], list(range(n, 2 * n))]
                    for i in range(n):
                        j = (i + 1) % n
                        faces.append([i, j, n + j, n + i])
                data = (json.dumps(candidate(faces)) + "\n").encode()
                (folder / "candidates.jsonl").write_bytes(data)
                meta = dict(
                    pass_number=n,
                    candidates=1,
                    enumeration_exhausted=True,
                    catalogue_sha256=sha256(data).hexdigest(),
                )
                summary = json.dumps(meta).encode()
                (folder / "summary.json").write_bytes(summary)
                receipt = json.dumps(
                    dict(
                        run_id=manifest["run_id"],
                        stage=n,
                        report=dict(meta, topology=True, unique_ids=True),
                        evidence={"summary.json": sha256(summary).hexdigest()},
                    )
                ).encode()
                (source / "receipts" / (part + ".json")).write_bytes(receipt)
                receipts[part] = sha256(receipt).hexdigest()
            (source / "complete.json").write_text(json.dumps(dict(manifest, receipts=receipts)))

            command = [
                sys.executable,
                "-B",
                str(ROOT / "filter"),
                "all",
                "--input",
                str(source),
                "--output",
                str(destination),
                "--workers",
                "1",
            ]

            def run(*options):
                return subprocess.run([*command, *options], capture_output=True, text=True)

            for option in ([], ["--verify"], ["--resume"]):
                result = run(*option)
                self.assertEqual(result.returncode, 0, result.stderr + result.stdout)
            receipt = json.loads((destination / "complete.json").read_bytes())
            self.assertEqual(receipt["totals"], dict(F=9, FE=9, FDE=9))
            receipt["totals"]["FDE"] = 8
            (destination / "complete.json").write_text(json.dumps(receipt))
            self.assertEqual(run("--verify").returncode, 1)


if __name__ == "__main__":
    unittest.main()
