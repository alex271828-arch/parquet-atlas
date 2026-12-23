"""Work in empty disposable roots. Do not import control catalogues."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import pipeline as driver


class PipelineTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name) / 'new'

    def call(self, *args, ok=True):
        run = subprocess.run([str(ROOT/'census'), *args, '--output', str(self.work)],
                             env={**os.environ, 'CENSUS_PYTHON': sys.executable},
                             text=True, capture_output=True)
        self.assertEqual(ok, run.returncode == 0, run.stdout + run.stderr)
        return run.stdout

    def test_full_plan(self):
        self.assertEqual(driver.plan('all'), (11,9,7,'ambient',10,8,6,5,4,3))
        for n in (8, 10):
            self.assertEqual(driver.plan(str(n)), (9, 7, 'ambient', n))
        self.assertEqual(driver.sizes(10), [3,4,5,6,8,10])
        self.assertEqual(driver.sizes(8), [3,4,5,6,8])
        resolved = set()
        for n in driver.ORDER:
            menu = json.loads(self.call(str(n), '--links'))
            self.assertTrue(menu['marked_links'])
            self.assertTrue(all(n in w for w in menu['marked_links']))
            self.assertEqual(sorted({k for w in menu['links'] for k in w}), driver.sizes(n))
            self.assertTrue(all(resolved.isdisjoint(w) for w in menu['links']))
            resolved.add(n)
        self.assertFalse(self.work.exists())

    def test_refuse_prior_data(self):
        self.work.mkdir()
        old = self.work/'candidates.jsonl'
        old.write_text('unrelated data')
        self.call('3', ok=False)
        self.call('3', '--resume', ok=False)
        self.assertEqual(list(self.work.iterdir()), [old])

    def test_pause_change_workers_deep_verify_and_detect_edits(self):
        self.call('3', '--workers', '1', '--deep', '--seconds', '0.000001', ok=False)
        self.assertFalse(json.loads(self.call('3', '--status'))['complete'])
        self.assertFalse((self.work/'receipts/pass-03.json').exists())
        self.call('4', '--workers', '1', '--resume', ok=False)
        self.call('3', '--workers', '2', '--resume', '--deep')
        self.call('3', '--verify', '--deep', '--workers', '2')
        self.assertTrue(json.loads(self.call('3', '--status'))['complete'])
        self.call('3', ok=False)
        self.call('3', '--resume', ok=False)
        folder = self.work/'pass-03'
        record = json.loads((self.work/'receipts/pass-03.json').read_text())
        self.assertTrue(record['report']['independent_topology_and_canonicalization'])
        # An unaccounted root must stop the audit even if the total in the
        # summary still agrees with the number of rows.
        marker = next((folder/'coverage').glob('*.done'))
        old = marker.read_bytes()
        marker.unlink()
        self.call('3', '--verify', ok=False)
        marker.write_bytes(old)
        with (folder/'candidates.jsonl').open('a') as f:
            f.write('\n')
        self.call('3', '--verify', ok=False)

    def test_odd_evidence_requires_complete_cover(self):
        import proof_checks
        import sqlite3
        from hashlib import sha256
        base = self.work/'proof/n11'
        base.mkdir(parents=True)
        with sqlite3.connect(base/'coverage.sqlite') as db:
            db.executescript("""
            CREATE TABLE binding(id TEXT,n INTEGER);
            INSERT INTO binding VALUES('s',11);
            CREATE TABLE boxes(c TEXT, i INTEGER, d INTEGER, possible INTEGER);
            """)
            db.executemany('INSERT INTO boxes VALUES(?,?,8,0)', [('X',i) for i in range(256)])
        result = dict(plan=dict(n=11, intervals=['X']), source_sha256='s',
                      status='exhausted-provisional', count=1, bodies=[{}], finite={},
                      coverage=dict(X=dict(open=[], first_depth=8, leaves=256, depth=8, mass='1')))
        path = base/'result.json'
        path.write_text(json.dumps(result))
        binding = dict(proof_report='proof/n11/result.json',
                       proof_report_sha256=sha256(path.read_bytes()).hexdigest())
        proof_checks.check_cover(self.work, 11, binding, 's')
        with sqlite3.connect(base/'coverage.sqlite') as db:
            db.execute('DELETE FROM boxes WHERE i=72')
        with self.assertRaises(ValueError):
            proof_checks.check_cover(self.work, 11, binding, 's')


if __name__ == '__main__':
    unittest.main()
