from contextlib import closing, redirect_stdout
import io
import json
from pathlib import Path
import sqlite3
import sys
from tempfile import TemporaryDirectory
import unittest

from parquet_sixty_b9_batch_store import Store
from parquet_sixty_b9_combine_hosts import combine
from parquet_sixty_b9_partition import split


class CombineHostsTest(unittest.TestCase):
    def test_live_wal_partial_and_finished_and_failed_transfer(self):
        with TemporaryDirectory() as temp, redirect_stdout(io.StringIO()):
            p = Path(temp)
            store = Store(p / "original", ())
            plan = dict(layers=[1,4], roots=[], interior={"1": {}, "4": {}}, depth=2)
            store.db.execute("UPDATE meta SET value=? WHERE key='plan'", (json.dumps(plan),))
            for i in plan["layers"]:
                store.angular(f"a:{i}:0:0", i, False, [0], f"a:{i}:0:0", "pro")
            store.db.close()
            split(p / "original", [1], p / "pair")
            commands = {s: [sys.executable, "-", str(p / "pair" / s), s] for s in ("air","cloud")}
            # The partial branch must never run this report program. The completed
            # branch must pass both --strict and the joined checkpoint directory.
            report = p / "fake_report.py"
            report.write_text("import sys,pathlib\nassert '--strict' in sys.argv\n"
                              "pathlib.Path(sys.argv[sys.argv.index('--output')+1]).write_text('called')")
            with closing(sqlite3.connect(p / "pair/air/sweep.sqlite")) as writer, \
                    closing(sqlite3.connect(p / "pair/cloud/sweep.sqlite")) as other:
                for db in (writer, other):
                    db.execute("PRAGMA journal_mode=WAL")
                    db.execute("PRAGMA wal_autocheckpoint=0")
                writer.execute("UPDATE tasks SET state='done',owner='WAL-only marker'")
                writer.commit()
                self.assertGreater((p / "pair/air/sweep.sqlite-wal").stat().st_size, 32)
                partial = combine(p / "joined", commands, report)
                self.assertFalse((partial / "summary.json").exists())
                with closing(sqlite3.connect(partial / "sweep.sqlite")) as db:
                    self.assertEqual(db.execute("SELECT owner FROM tasks WHERE layer=1").fetchone(),
                                     ("WAL-only marker",))
                self.assertEqual((p / "joined/latest").resolve(), partial)
                broken = {**commands, "cloud": [sys.executable, "-c",
                          "import sys; sys.stdin.buffer.read(); print('{}')"]}
                with self.assertRaisesRegex(ValueError, "Invalid cloud snapshot header"):
                    combine(p / "joined", broken, report)
                self.assertEqual((p / "joined/latest").resolve(), partial)
                self.assertFalse(list((p / "joined").glob(".downloads-*")))
                other.execute("UPDATE tasks SET state='done'")
                other.commit()
                final = combine(p / "joined", commands, report)
                self.assertEqual((final / "summary.json").read_text(), "called")
                self.assertEqual((p / "joined/latest").resolve(), final)
                self.assertTrue((partial / "sweep.sqlite").is_file())
                self.assertEqual(set(json.loads((final / "snapshots.json").read_text())), {"air","cloud"})


if __name__ == "__main__":
    unittest.main()
