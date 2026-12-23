"""In-memory transport and journal tests. No SSH, launchers or production data."""
from contextlib import redirect_stdout, redirect_stderr
from hashlib import sha256
from io import StringIO
from itertools import count
from types import SimpleNamespace
import json
from pathlib import Path
import sqlite3
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import all_passes
import catalogue
import cluster
import engine
import ledger
import wire


def fake_data(n):
    # Only the transport and ledger are under test. No geometric claims.
    return [(json.dumps(dict(candidate_id=sha256(repr((-1,((i,),))).encode()).hexdigest(),
                             faces=[[i]],schema='srp-closed-candidate-v1'))+'\n').encode()
            for i in range(n)]


def verdict(stage, faces, options):
    return dict(excluded=bool(faces[0][0]%2),reason='synthetic',padding='x'*500)


class Peer:
    def __init__(self, group, name, disconnect=False):
        self.name = name
        self.group = group
        self.pending = {}
        self.ready = {'workers':2}
        self.disconnect = disconnect

    def close(self):
        pass

    def send(self, frame):
        if self.disconnect:
            self.group.events.put((self, {'disconnected':'test'}))
        else:
            self.group.events.put((self,wire.parse(wire.compute(frame))))


class ClusterTests(unittest.TestCase):
    def setUp(self):
        mock = patch.object(engine,'evaluate',verdict)
        mock.start()
        self.addCleanup(mock.stop)

    def test_wire_binding(self):
        task = ('FE',5,{},50,171,fake_data(2))
        key, frame = wire.request(task)
        response = wire.parse(wire.compute(frame))
        self.assertEqual(response['key'],key)
        self.assertEqual(wire.validate(task,response),engine.process(task))
        with self.assertRaises(ValueError):
            wire.validate(task,dict(response,rows=response['rows'][::-1]))
        with self.assertRaises(ValueError):
            wire.validate(task,dict(response,end=0))
        with self.assertRaises(ValueError):
            wire.validate(task,dict(response,rows=[]))
        with self.assertRaises(EOFError):
            wire.parse(frame[:-2])

    def test_mixed_hosts_resume_and_reassignment(self):
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()), redirect_stderr(StringIO()):
            local = Path(tmp)
            source = local/'input'
            lines = fake_data(31)
            source.write_bytes(b''.join(lines))
            digest = catalogue.sha(source)
            group = cluster.Cluster({},False,'s1')
            group.nodes = [Peer(group,'local'),Peer(group,'peer-a',True),Peer(group,'peer-b')]
            db = sqlite3.connect(':memory:')
            self.addCleanup(db.close)
            ledger.init(db,dict(run_id='mock',source={'pass_number':5,'run_id':'synthetic'}))
            db.execute("INSERT INTO stages(stage,total) VALUES('FE',31)")
            db.commit()
            actual = group.dispatch
            def interrupt(tasks):
                for i, receipt in enumerate(actual(tasks)):
                    if i == 12:
                        raise KeyboardInterrupt
                    yield receipt
            clock = SimpleNamespace(monotonic=count(0,2).__next__)
            with patch.object(group,'dispatch',interrupt), patch.object(ledger,'time',clock), self.assertRaises(KeyboardInterrupt):
                ledger.scan(db,'FE',5,source,{},1,(31,0,0,0),group)
            self.assertGreater(group.requeued['peer-a'],0)
            # Simulate the most recent checkpoint and a new host mix.
            db.rollback()
            self.assertEqual(db.execute('SELECT done FROM stages').fetchone(),(12,))
            new = cluster.Cluster({},False,'s2')
            new.nodes = [Peer(new,'local'),Peer(new,'extra')]
            kept,sha = ledger.run_stage(db,source,local,5,'FE',31,digest,1,{},new)
            self.assertEqual(kept,16)
            file = local/'5FE.jsonl'
            self.assertEqual(catalogue.sha(file),sha)
            published = [json.loads(x) for x in file.read_bytes().splitlines()]
            self.assertEqual([x['faces'][0][0] for x in published],list(range(0,31,2)))
            self.assertEqual([x['5FE'] for x in published],['5FE'+str(i) for i in range(1,17)])
            ledger.publish(db,source,file,5,'FE',digest,verify=True)
            self.assertEqual(set(db.execute('SELECT DISTINCT producer FROM chunks')),
                             {('s1/local',),('s1/peer-b',),('s2/local',),('s2/extra',)})

    def test_abort_on_loss_in_strict_mode(self):
        group = cluster.Cluster({},True,'test')
        group.nodes = [Peer(group,'peer-a',True),Peer(group,'local')]
        with redirect_stderr(StringIO()), self.assertRaises(RuntimeError):
            list(group.dispatch([('FE',5,{},1,0,fake_data(1))]))

    def test_local_defaults_and_explicit_selection(self):
        args = SimpleNamespace(workers=0, extra=None, hosts=None)
        specs = all_passes.machines(args)
        self.assertEqual(specs, {'local': {'workers': 0}})
        command, packet = cluster.launch(specs['local'], catalogue.sources())
        self.assertIsNone(packet)
        self.assertEqual(command[0], sys.executable)
        with TemporaryDirectory() as tmp:
            args.extra = Path(tmp)/'nodes.json'
            args.extra.write_text(json.dumps({'peer-a': {'host': 'test.invalid', 'workers': 2}}))
            args.workers = 3
            self.assertEqual(all_passes.machines(args)['local']['workers'],3)
            self.assertEqual(all_passes.machines(args)['peer-a']['workers'],2)
            args.hosts = 'local'
            self.assertEqual(list(all_passes.machines(args)), ['local'])
            args.hosts = 'peer-a'
            with self.assertRaises(ValueError):
                all_passes.machines(args)

    def test_worker_limits(self):
        group = cluster.Cluster({}, False, 'capacity')
        for name, count in {'local':10, 'peer-a':10, 'peer-b':32, 'peer-c':48}.items():
            peer = Peer(group, name)
            peer.ready['workers'] = count
            group.nodes.append(peer)
        self.assertEqual(sum(p.ready['workers'] for p in group.nodes),100)
        tasks = [('FDE',5,{},i+1,0,[line]) for i,line in enumerate(fake_data(250))]
        with redirect_stdout(StringIO()):
            results = list(group.dispatch(tasks))
        self.assertEqual(sorted(r[0] for r in results),list(range(1,251)))
        self.assertEqual(sum(r[-1]=='capacity/peer-c' for r in results[:200]),96)

    def test_worker_error_is_not_a_result(self):
        group = cluster.Cluster({}, False, 'test')
        failing = Peer(group, 'peer-c')
        group.nodes = [failing]
        failing.send = lambda frame: group.events.put((failing, {'error':'synthetic exception'}))
        with self.assertRaisesRegex(RuntimeError, 'synthetic exception'):
            list(group.dispatch([('FE',5,{},1,0,fake_data(1))]))

    def test_source_packet(self):
        hashes = catalogue.sources()
        cmd, data = cluster.launch({'host':'test.invalid'}, hashes)
        self.assertIn('StrictHostKeyChecking=yes',cmd)
        packet = wire.parse(data)
        self.assertEqual(packet['hashes'],hashes)
        self.assertEqual(set(packet['files']),set(hashes))
        self.assertIn('worker.py',hashes)
        self.assertTrue(all(not Path(p).is_absolute() and '..' not in Path(p).parts for p in hashes))


if __name__ == '__main__':
    unittest.main()
