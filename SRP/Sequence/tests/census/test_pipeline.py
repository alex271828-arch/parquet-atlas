"""Work in empty disposable roots. Do not import control catalogues."""

import json
import subprocess
import sys
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path
from unittest.mock import patch

from srp.census import census as driver
from srp.census import verify

ROOT = Path(__file__).resolve().parents[2]


class PipelineTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name) / "new"

    def call(self, *args, ok=True, stdlib=True, error=None):
        flags = ["-E", "-S", "-B"] if stdlib else []
        run = subprocess.run(
            [sys.executable, *flags, str(ROOT / "census"), *args, "--output", str(self.work)],
            text=True,
            capture_output=True,
        )
        self.assertEqual(ok, run.returncode == 0, run.stdout + run.stderr)
        if error is not None:
            self.assertIn(error, run.stderr)
        return run.stdout

    def test_full_plan(self):
        self.assertEqual(driver.plan("all"), (11, 9, 7, "ambient", 10, 8, 6, 5, 4, 3))
        for n in (8, 10):
            self.assertEqual(driver.plan(str(n)), (9, 7, "ambient", n))
        self.assertEqual(driver.sizes(10), [3, 4, 5, 6, 8, 10])
        self.assertEqual(driver.sizes(8), [3, 4, 5, 6, 8])
        plan = json.loads(self.call("all", "--plan"))
        self.assertEqual(
            [row["stage"] for row in plan], [driver.label(s) for s in driver.plan("all")]
        )

    def test_disk_uses_33rd_option(self):
        # This decagon collar loses all nine completions with 32-bit masks.
        # Run it in isolation so no earlier collar can cover a branch.
        from srp.census.disk import prepare

        self.work.mkdir()
        prepare(self.work, 10)
        subprocess.run([str(self.work / "disks"), "295"], cwd=self.work, check=True)
        journal = self.work / "raw/295.jsonl"
        receipt = (self.work / "coverage/295.done").read_text().split()
        self.assertEqual(list(map(int, receipt)), [244, journal.stat().st_size])
        entries = journal.read_text().splitlines()
        self.assertEqual(len(entries), 9)
        self.assertEqual(len(set(entries)), 9)
        for row in entries:
            text, collar = row.split("\t")
            self.assertEqual(collar, "295")
            faces = json.loads(text)
            verify.topology(faces, 1 + max(map(max, faces)), deep=True)

    def test_split_collar_resume_with_different_worker_counts(self):
        from srp.census import disk

        self.work.mkdir()
        data = disk.prepare(self.work, 10)
        journal = self.work / "raw/295.jsonl"
        receipt = self.work / "coverage/295.done"
        folder = self.work / "parts/295"
        plan = folder / "plan.json"
        progress = disk.Progress(self.work, data, 0)
        disk.enumerate_disks(self.work, {295}, 1, progress)
        serial = journal.read_bytes()
        receipt.unlink()
        journal.unlink()

        # Pause on the first split. Force another split inside a proper
        # subinterval before letting one worker finish the entire partition.
        def size():
            return len(json.loads(plan.read_text())) if plan.exists() else 0

        with patch.object(disk, "SHARE_INTERVAL", 8):
            for workers in (2, 5):
                before = size()
                with patch.object(progress, "stop", lambda: size() > before):
                    self.assertEqual(disk.enumerate_disks(self.work, {295}, workers, progress), set())
                self.assertGreater(size(), before)
                self.assertFalse(receipt.exists())
                with (folder / "0.jsonl").open("ab") as f:
                    f.write(b"uncommitted")
        count = size()
        self.assertEqual(disk.enumerate_disks(self.work, {295}, 1, progress), {295})
        self.assertEqual(journal.read_bytes(), serial)
        self.assertEqual(verify.check_disk_receipt(receipt), (244, len(serial)))
        self.assertEqual(len(receipt.read_text().splitlines()), 1 + count)
        self.assertFalse(folder.exists())

    def test_disk_receipt_requires_an_exact_partition(self):
        marker = self.work.with_suffix(".done")
        # A replayed ancestor may already be covered by an earlier collar,
        # leaving a legitimate middle interval with no new nodes.
        good = "5 9 3\n2 4\t-\t0 2\n0 0\t0 2\t0 10\n3 5\t0 10\t-\n"
        marker.write_text(good)
        self.assertEqual(verify.check_disk_receipt(marker), (5, 9))
        for bad in (
            good.replace("0 0\t0 2", "0 0\t0 1"),
            good.replace("0 0\t0 2", "0 0\t0 3"),
            good.replace("0 0\t0 2\t0 10\n", ""),
            good.replace("0 10\t-", "0 10\t1"),
            good.replace("5 9", "5 8"),
        ):
            marker.write_text(bad)
            with self.assertRaises(ValueError):
                verify.check_disk_receipt(marker)

    def check_menu(self, n, stdlib):
        menu = json.loads(self.call(str(n), "--links", stdlib=stdlib))
        resolved = set(driver.ORDER[: driver.ORDER.index(n)])
        self.assertTrue(menu["marked_links"])
        self.assertTrue(all(n in w for w in menu["marked_links"]))
        self.assertEqual(sorted({k for w in menu["links"] for k in w}), driver.sizes(n))
        self.assertTrue(all(resolved.isdisjoint(w) for w in menu["links"]))
        self.assertFalse(self.work.exists())

    def test_disk_menus_without_site_packages(self):
        for n in (3, 4, 5, 6, 8, 10):
            with self.subTest(n=n):
                self.check_menu(n, stdlib=True)

    def test_missing_flint_stops_before_starting_a_marked_proof(self):
        for selection in ("7", "8", "9", "10", "11", "all"):
            with self.subTest(selection=selection):
                self.call(selection, ok=False, error="requires python-flint")
                self.assertFalse((self.work / "run.json").exists())

    @unittest.skipUnless(find_spec("flint"), "Marked-face proofs use python-flint")
    def test_marked_menus(self):
        for n in driver.ODD:
            with self.subTest(n=n):
                self.check_menu(n, stdlib=False)

    def test_source_dependencies(self):
        common = {"census", "census.py", "combinatorics.py", "verify.py"}
        for selection in ["3", "4", "5", "6", "7", "8", "9", "10", "11", "all"]:
            with self.subTest(selection=selection):
                paths = driver.sources(driver.plan(selection))
                expected = set(common)
                if selection not in {"7", "9", "11"}:
                    expected.update({"disk.py", "disks.cpp"})
                if selection not in {"3", "4", "5", "6"}:
                    expected.add("marked.py")
                if selection in {"7", "8", "10", "all"}:
                    expected.add("heptagon.py")
                self.assertEqual({Path(p).name for p in paths}, expected)

    def test_resume_replays_exclusions(self):
        from srp.census.disk import Progress, domain, screen

        data = domain(3)
        gates = self.work / "gates"
        gates.mkdir(parents=True)
        progress = Progress(self.work, data, 0)
        rejected, kept = screen(self.work, data, 1, progress)
        self.assertEqual(rejected | kept, set(range(len(data["cycles"]))))
        self.assertTrue(rejected)
        for path in gates.glob("*.json"):
            rows = json.loads(path.read_text())
            for row in rows:
                if row["excluded"]:
                    row["certificate"] = {"test": "unknown"}
                    path.write_text(json.dumps(rows))
                    with self.assertRaisesRegex(ValueError, "failed replay"):
                        screen(self.work, data, 1, progress)
                    return
        self.fail("Expected at least one geometric exclusion")

    @unittest.skipUnless(find_spec("flint"), "Marked-face proofs use python-flint")
    def test_auxiliary_alphabet(self):
        from flint import ctx

        from srp.census.marked import audit_domain

        precision = ctx.prec
        smaller = audit_domain(8)
        larger = audit_domain(10)
        self.assertEqual(ctx.prec, precision)
        self.assertTrue(set(smaller["retained"]).issubset(larger["retained"]))
        self.assertTrue(all(n in larger["allowed_face_sizes"] for n in (7, 9)))

    def test_refuse_prior_data(self):
        self.work.mkdir()
        old = self.work / "candidates.jsonl"
        old.write_text("unrelated data")
        self.call("3", ok=False)
        self.call("3", "--resume", ok=False)
        self.assertEqual(list(self.work.iterdir()), [old])

    def test_pause_change_workers_deep_verify_and_detect_edits(self):
        self.call("3", "--workers", "1", "--deep", "--seconds", "0.000001", ok=False)
        self.assertFalse(json.loads(self.call("3", "--status"))["complete"])
        self.assertFalse((self.work / "receipts/pass-03.json").exists())
        self.call("4", "--workers", "1", "--resume", ok=False)
        self.call("3", "--workers", "2", "--resume", "--deep")
        self.call("3", "--verify", "--deep", "--workers", "2")
        self.assertTrue(json.loads(self.call("3", "--status"))["complete"])
        self.call("3", ok=False)
        self.call("3", "--resume", ok=False)
        runtime = json.loads((self.work / "run.json").read_text())["runtime"]
        self.assertNotIn("flint", runtime)
        self.assertNotIn("python_flint", runtime)
        folder = self.work / "pass-03"
        record = json.loads((self.work / "receipts/pass-03.json").read_text())
        self.assertTrue(record["report"]["independent_topology_and_canonicalization"])
        # An unaccounted root must stop the audit even if the total in the
        # summary still agrees with the number of rows.
        marker = next((folder / "coverage").glob("*.done"))
        old = marker.read_bytes()
        marker.unlink()
        self.call("3", "--verify", ok=False)
        marker.write_bytes(old)
        with (folder / "candidates.jsonl").open("a") as f:
            f.write("\n")
        self.call("3", "--verify", ok=False)

    def test_odd_evidence_requires_complete_cover(self):
        import sqlite3
        from hashlib import sha256

        base = self.work / "proof/n11"
        base.mkdir(parents=True)
        with sqlite3.connect(base / "coverage.sqlite") as db:
            db.executescript("""
            CREATE TABLE binding(id TEXT,n INTEGER);
            INSERT INTO binding VALUES('s',11);
            CREATE TABLE boxes(c TEXT, i INTEGER, d INTEGER, possible INTEGER);
            """)
            db.executemany("INSERT INTO boxes VALUES(?,?,8,0)", [("X", i) for i in range(256)])
        result = dict(
            plan=dict(n=11, intervals=["X"]),
            source_sha256="s",
            status="exhausted-provisional",
            count=1,
            bodies=[{}],
            finite={},
            coverage=dict(X=dict(open=[], first_depth=8, leaves=256, depth=8, mass="1")),
        )
        path = base / "result.json"
        path.write_text(json.dumps(result))
        binding = dict(
            proof_report="proof/n11/result.json",
            proof_report_sha256=sha256(path.read_bytes()).hexdigest(),
        )
        verify.check_cover(self.work, 11, binding, "s")
        with sqlite3.connect(base / "coverage.sqlite") as db:
            db.execute("DELETE FROM boxes WHERE i=72")
        with self.assertRaises(ValueError):
            verify.check_cover(self.work, 11, binding, "s")


if __name__ == "__main__":
    unittest.main()
