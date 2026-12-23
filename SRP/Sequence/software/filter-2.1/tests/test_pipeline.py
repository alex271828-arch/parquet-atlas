"""Exercise the Filter journal and CLI on a self-contained miniature Census."""
from argparse import Namespace
from collections import Counter
from contextlib import closing, redirect_stdout
from hashlib import sha256
from io import StringIO
from itertools import count
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import engine
import ledger
import pipeline


# Oriented dual breadth-first face lists. The middle map is a cube with one
# corner cut off. The opposite angle pins on edge 0-3 are 60 and 90 degrees.
PYRAMID = [[0,1,2], [1,0,3], [2,1,3,4,5], [0,2,5], [3,0,4], [5,4,0]]
CUT_CUBE = [[0,1,2], [1,0,3,4,5], [2,1,5,6,7], [0,2,7,8,3],
            [4,3,8,9], [5,4,9,6], [7,6,9,8]]
PRISM = [[0,1,2,3], [1,0,4,5], [2,1,5,6,7], [3,2,7,8], [0,3,8,9,4],
         [5,4,9,6], [7,6,9,8]]


def candidate(faces):
    key = sha256(repr((-1, tuple(map(tuple, faces)))).encode('ascii')).hexdigest()
    return dict(schema='srp-closed-candidate-v1', candidate_id=key,
                origin=dict(marked_face=5), faces=faces,
                vertex_count=len({v for f in faces for v in f}),
                edge_count=sum(map(len, faces))//2, face_count=len(faces),
                face_counts={str(k):v for k,v in Counter(map(len, faces)).items()})


class PipelineTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)/'census'
        self.out = Path(tmp.name)/'filter'
        self.journal = self.out/'filter.sqlite'
        self.source = self.root/'pass-05'/'candidates.jsonl'
        self.receipt = self.root/'receipts'/'pass-05.json'
        self.source.parent.mkdir(parents=True)
        self.receipt.parent.mkdir()
        self.rows = list(map(candidate, (PYRAMID, CUT_CUBE, PRISM)))
        self.source.write_bytes(b''.join((json.dumps(r)+'\n').encode() for r in self.rows))
        (self.root/'run.json').write_text(json.dumps(dict(version='2.0', run_id='fixture', plan=[5])))
        meta = dict(pass_number=5, candidates=len(self.rows), enumeration_exhausted=True,
                    catalogue_sha256=sha256(self.source.read_bytes()).hexdigest())
        summary = self.source.with_name('summary.json')
        summary.write_text(json.dumps(meta))
        self.receipt.write_text(json.dumps(dict(
            run_id='fixture', stage=5, report=dict(meta, topology=True, unique_ids=True),
            evidence={'summary.json':sha256(summary.read_bytes()).hexdigest()})))

    def cli(self, *options, success=True):
        command = [sys.executable, '-B', str(ROOT/'filter'), '5', '--input', str(self.root),
                   '--output', str(self.out), '--workers', '2', *options]
        result = subprocess.run(command, env=dict(os.environ, SRP_FILTER_PYTHON=sys.executable),
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0 if success else 1, result.stdout+result.stderr)
        self.assertNotIn('Traceback', result.stderr)

    def test_census_binding(self):
        raw = self.receipt.read_bytes()
        self.receipt.unlink()
        self.cli(success=False)
        receipt = json.loads(raw)
        receipt['report']['topology'] = False
        self.receipt.write_text(json.dumps(receipt))
        self.cli(success=False)
        self.receipt.write_bytes(raw)
        self.source.write_bytes(self.source.read_bytes()+b'\n')
        self.cli(success=False)
        self.assertFalse(self.journal.exists())

    def test_out_of_order_interrupt_and_resume(self):
        # Deliver only the middle batch, advancing the commit clock without sleeps.
        def interrupted(function, tasks, workers):
            yield function(list(tasks)[1])
            raise KeyboardInterrupt

        args = Namespace(n=5, input=self.root, output=self.out, workers=1,
                         status=False, through='F', resume=False, verify=False, replay=None, tune=0)
        clock = Namespace(monotonic=count(0, 2).__next__)
        with patch.dict(ledger.CHUNK, F=1), redirect_stdout(StringIO()):
            with patch.object(ledger, 'time', clock), patch.object(ledger, 'jobs', interrupted):
                with self.assertRaises(KeyboardInterrupt):
                    pipeline.run(args)
            self.assertFalse((self.out/'5F.jsonl').exists())
            with closing(sqlite3.connect(self.journal)) as db:
                self.assertEqual(db.execute('SELECT ordinal,excluded FROM decisions').fetchall(), [(2,1)])
                self.assertEqual(db.execute('SELECT done,sha FROM stages').fetchall(), [(1,None)])
            args.resume = True
            with patch.object(ledger, 'process', wraps=engine.process) as process:
                pipeline.run(args)
                self.assertEqual([call.args[0][3] for call in process.call_args_list], [1,3])

        summary = self.out/'summary.json'
        self.assertFalse(json.loads(summary.read_bytes())['complete'])
        self.cli('--verify')
        report = self.out/'5F.json'
        original = json.loads(report.read_bytes())
        report.unlink()  # Crash between recording the stage digest and saving its report.
        self.cli('--verify', success=False)
        self.cli('--resume')
        self.assertEqual(json.loads(report.read_bytes()), original)
        info = json.loads(summary.read_bytes())
        self.assertTrue(info['complete'])
        expected = [self.rows[0].copy(), self.rows[2].copy()]
        for stage in ('F', 'FE', 'FDE'):
            label = '5'+stage
            for index, row in enumerate(expected, 1):
                row[label] = label+str(index)
            data = (self.out/(label+'.jsonl')).read_bytes()
            self.assertEqual(list(map(json.loads, data.splitlines())), expected)
            self.assertEqual(info['stages'][stage]['sha256'], sha256(data).hexdigest())
        self.cli('--verify')
        self.cli('--replay', 'all')
        self.cli('--replay', self.rows[1]['candidate_id'])
        self.cli('--replay', self.rows[0]['candidate_id'], success=False)

    def test_audit_detects_tampering(self):
        self.cli('--through', 'F')
        self.cli('--verify')
        summary = self.out/'summary.json'
        report = self.out/'5F.json'
        data = self.out/'5F.jsonl'
        for path, changed in (
            (summary, None),
            (summary, json.dumps(dict(json.loads(summary.read_bytes()), complete=True)).encode()),
            (report, json.dumps(dict(json.loads(report.read_bytes()), reasons={})).encode()),
            (data, b''.join(reversed(data.read_bytes().splitlines(keepends=True)))),
        ):
            with self.subTest(file=path.name, missing=changed is None):
                original = path.read_bytes()
                if changed is None:
                    path.unlink()
                else:
                    path.write_bytes(changed)
                self.cli('--verify', success=False)
                path.write_bytes(original)
        # Keep the verdict unchanged. Its evidence digest must still detect an edit.
        with closing(sqlite3.connect(self.journal)) as db, db:
            blob, = db.execute('SELECT proof FROM decisions WHERE excluded=1').fetchone()
            verdict = engine.unpack(blob)
            self.assertEqual(verdict['stage'], 'gram')
            verdict['check']['excluded'] = False
            db.execute('UPDATE decisions SET proof=? WHERE excluded=1', (engine.pack(verdict),))
        self.cli('--verify', success=False)


if __name__ == '__main__':
    unittest.main()
