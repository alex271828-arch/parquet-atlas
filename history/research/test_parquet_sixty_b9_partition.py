from contextlib import closing
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from parquet_sixty_b9_batch_store import Store, pack, unpack
from parquet_sixty_b9_partition import split, merge
from parquet_sixty_trivalent_sweep import encode_code, fingerprint


class PartitionTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.src = self.dir / "source"
        self.pair = self.dir / "pair"
        self.out = self.dir / "joined"
        store = Store(self.src, ())
        plan = dict(layers=[1, 4], depth=2, roots=[], interior={})
        for i in plan["layers"]:
            plan["roots"].append(dict(layer=i, reverse=False, prefix=[0]))
            plan["interior"][str(i)] = dict(forward=1, reverse=2)
            key = f"a:{i}:0:0"
            store.angular(key, i, False, [0], key, "air" if i == 1 else "pro")
        store.db.execute("UPDATE meta SET value=? WHERE key='plan'", (json.dumps(plan),))
        store.db.execute("UPDATE tasks SET state='leased',token='old',owner='old',expiry=123")
        self.code = encode_code([[1, 2, 3]])
        self.digest = fingerprint(self.code)
        self.key = "m:" + self.digest
        self.insert_metric(store.db, 4, self.code, "realized")
        store.db.close()
        split(self.src, [1], self.pair)

    def insert_metric(self, db, layer, code, status):
        result = dict(unmarked_map_sha256=self.digest, unmarked_code=code, metric_status=status,
                      metric=dict(status=status), layer=layer, route=[0, layer])
        db.execute("""INSERT INTO tasks(key,kind,layer,rev,route,root,home,state,input,result)
                      VALUES(?,'metric',?,0,?,?,'air','done',?,?)""",
                   (self.key, layer, json.dumps([0, layer]), f"a:{layer}:0:0", pack(code), pack(result)))

    def duplicate(self, code, status):
        with closing(sqlite3.connect(self.pair / "air/sweep.sqlite")) as db, db:
            self.insert_metric(db, 1, code, status)

    def rejoin(self):
        merge(self.pair / "manifest.json", self.pair / "air", self.pair / "cloud", self.out)

    def test_rejoin_cross_layer_and_restore_release(self):
        self.duplicate(self.code, "realized")
        for side, i in (("air", 1), ("cloud", 4)):
            store = Store(self.pair / side, [i])
            self.assertEqual(tuple(store.db.execute(
                "SELECT state,token,owner,expiry FROM tasks WHERE kind='angular'").fetchone()),
                             ("ready", None, None, None))
            store.db.close()
        self.rejoin()
        store = Store(self.out, [1, 4])
        row = store.db.execute("SELECT layer,route,result FROM tasks WHERE key=?", (self.key,)).fetchone()
        self.assertEqual((row["layer"], json.loads(row["route"]), unpack(row["result"])["layer"]), (4, [0, 4], 4))
        self.assertEqual(store.db.execute("SELECT count(*) FROM tasks").fetchone()[0], 3)
        store.db.close()
        with self.assertRaisesRegex(ValueError, "already exists"):
            self.rejoin()

    def test_incompatible_code_has_no_output(self):
        self.duplicate([[1, 2, 5]], "realized")
        with self.assertRaisesRegex(ValueError, "Conflicting full map codes"):
            self.rejoin()
        self.assertFalse(self.out.exists())

    def test_contradictory_proofs_have_no_output(self):
        self.duplicate(self.code, "infeasible")
        with self.assertRaisesRegex(ValueError, "Conflicting metric verdicts"):
            self.rejoin()
        self.assertFalse(self.out.exists())

    def test_wrong_pair_and_source_overwrite(self):
        other = self.dir / "different"
        split(self.src, [1], other)
        with self.assertRaisesRegex(ValueError, "does not belong"):
            merge(self.pair / "manifest.json", self.pair / "air", other / "cloud", self.out)
        self.assertFalse(self.out.exists())
        with self.assertRaisesRegex(ValueError, "already exists"):
            split(self.src, [1], self.src)

    def test_completed_sibling_wins_with_its_replay_origin(self):
        self.duplicate(self.code, "realized")
        with closing(sqlite3.connect(self.pair / "cloud/sweep.sqlite")) as db, db:
            db.execute("UPDATE tasks SET state='ready',result=NULL WHERE key=?", (self.key,))
        self.rejoin()
        with closing(sqlite3.connect(self.out / "sweep.sqlite")) as db:
            layer, blob = db.execute("SELECT layer,result FROM tasks WHERE key=?", (self.key,)).fetchone()
            self.assertEqual((layer, unpack(blob)["layer"]), (1, 1))


if __name__ == "__main__":
    unittest.main()
