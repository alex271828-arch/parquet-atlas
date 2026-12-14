"""Overlapping shard imports, rejected evidence and rollback across sources."""
import hashlib
import json
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path

from parquet_rim10_sweep_merge import _prefer, merge_sources


def dump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"))


class MergeTests(unittest.TestCase):
    def test_checkpoint_progress_and_positive_conflict(self):
        audit = {"search":{"nodes":5,"closed_leaves":3},"rejections":{},"unresolved_boundaries":[]}
        pending = {"layer_id":1,"count_audit":audit,"status":"needs_detail"}
        open_detail = {"new_pp_types":[],"metrically_excluded_maps":[],"unverified_candidates":[],
                       "angular_audit":audit}
        open_cert = dict(pending, status="open", detail=open_detail)
        complete = dict(open_cert, status="certified")
        self.assertTrue(_prefer(pending,open_cert))
        self.assertTrue(_prefer(open_cert,complete))
        self.assertFalse(_prefer(complete,open_cert))
        tetra = {"facets":[{"vertices":ring,"corner_labels":[3,3,3]}
                           for ring in ([0,1,2],[0,3,1],[1,3,2],[2,3,0])]}
        other = dict(complete,detail=dict(open_detail,new_pp_types=[tetra]))
        with self.assertRaisesRegex(ValueError, "contradicts"):
            _prefer(complete,other)

    def test_overlap_and_atomic_rejection(self):
        signature = "merge-test"
        family = {"marked":2, "oriented":2, "reflection_fixed":0, "symmetry":"asymmetric_rim",
                  "orientations_on_canonical_rim":1}
        bridges = [[3,6,6,3],[3,6,6,3],[6,3,6,3]]
        def make(path, indices=(), wrong_bridge=False):
            with closing(sqlite3.connect(path)) as db, db:
                db.executescript("""
                    CREATE TABLE meta(key TEXT PRIMARY KEY,value TEXT);
                    CREATE TABLE plan(id INTEGER PRIMARY KEY,rim TEXT,idx INTEGER,strips TEXT,
                                      bridges TEXT,counts TEXT,rank INTEGER);
                    CREATE TABLE results(id INTEGER PRIMARY KEY,status TEXT,cert TEXT,sha TEXT,has_new INTEGER);
                """)
                db.executemany("INSERT INTO meta VALUES(?,?)", [("signature",signature),("plan_sha256","plan")])
                for i in (1,2):
                    strips = [1,i,1]
                    db.execute("INSERT INTO plan VALUES(?,?,?,?,?,?,0)",
                               (i,"17-18-17",i,dump(strips),dump(bridges),dump(family)))
                    if i in indices:
                        c = {"input_sha256":signature, "layer_id":i, "rim":[17,18,17], "index":i,
                             "strip_assignments":strips, "bridge_words":[] if wrong_bridge else bridges,
                             "family":family, "method":"count","status":"certified","exception_reason":None,
                             "count_audit":{"search":{"nodes":3,"closed_leaves":2},
                                            "rejections":{},"unresolved_boundaries":[]}}
                        raw = dump(c)
                        db.execute("INSERT INTO results VALUES(?,?,?,?,0)",
                                   (i,c["status"],raw,hashlib.sha256(raw.encode()).hexdigest()))

        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            first,second,invalid = [root/name for name in ("part1.sqlite","part2.sqlite","invalid.sqlite")]
            make(first,[1])
            make(second,[1,2])
            make(invalid,[2],wrong_bridge=True)
            sink = root/"target.sqlite"
            make(sink)
            with closing(sqlite3.connect(sink)) as db:
                with self.assertRaises(ValueError):
                    merge_sources(db,[first,invalid],signature)
                self.assertEqual(db.execute("SELECT COUNT(*) FROM results").fetchone()[0],0)
                self.assertEqual(merge_sources(db,[first,second],signature),2)
                self.assertEqual(merge_sources(db,[first,second],signature),0)
                with closing(sqlite3.connect(second)) as damaged, damaged:
                    damaged.execute("UPDATE results SET sha='wrong' WHERE id=2")
                with self.assertRaises(ValueError):
                    merge_sources(db,[second],signature)
                self.assertEqual(db.execute("SELECT COUNT(*) FROM results").fetchone()[0],2)


if __name__ == "__main__":
    unittest.main()
