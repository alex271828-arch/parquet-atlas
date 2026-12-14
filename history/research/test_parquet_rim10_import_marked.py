"""Classical proof integrity and agreement with raw-oriented certificates."""
import copy
from contextlib import closing
import json
import sqlite3
import unittest

from parquet_rim10_sweep_merge import _prefer
from parquet_rim10_sweep_store import canonical,classical_signature,validate_cert


class ClassicalProofTests(unittest.TestCase):
    def test_marked_count_is_distinct_from_oriented_leaves(self):
        family = {"oriented":64,"marked":40}
        base = {"layer_id":3,"index":1,"rim":[17,17,17],"input_sha256":"test",
                "family":family,"strip_assignments":[1,1,1],"bridge_words":[[3,3,3]]*3}
        row = {"index":1,"known_family_marked_types":40,"nodes":755,"angular_marked_maps":40,
               "angular_exhausted":True,"unresolved_boundaries":[],"strip_assignments":[1,1,1],
               "bridge_words":[[3,3,3]]*3,"comparison":"exhausted angular set equals realized family lower bound"}
        legacy = dict(base,status="certified",method="classical_marked",classical_audit={
            "source_inputs_sha256":classical_signature(),"report_sha256":"a"*64,
            "marked_map_set_sha256":"b"*64, "distinct_marked_maps":40, "known_marked_maps":40, "layer":row})
        raw = dict(base,status="certified",method="count",exception_reason=None,
                   count_audit={"search":{"nodes":755,"closed_leaves":64},
                                "unresolved_boundaries":[], "rejections":{}})
        with closing(sqlite3.connect(":memory:")) as db:
            db.executescript("CREATE TABLE meta(key,value); CREATE TABLE plan(id,rim,idx,strips,bridges,counts);")
            db.execute("INSERT INTO meta VALUES ('signature','test')")
            db.execute("INSERT INTO plan VALUES (?,?,?,?,?,?)",(3,"17-17-17",1,canonical(row["strip_assignments"]),
                                                             canonical(row["bridge_words"]),canonical(family)))
            validate_cert(db,legacy)
            validate_cert(db,raw)
            self.assertFalse(_prefer(legacy,raw))
            self.assertFalse(_prefer(raw,legacy))
            bad=copy.deepcopy(legacy)
            bad["classical_audit"]["distinct_marked_maps"]=39
            with self.assertRaises(ValueError):validate_cert(db,bad)
            bad=copy.deepcopy(raw)
            bad["count_audit"]["search"]["closed_leaves"]=63
            with self.assertRaises(ValueError):_prefer(legacy,bad)
            bad=copy.deepcopy(legacy)
            bad["classical_audit"]["layer"]["unresolved_boundaries"]=[{}]
            with self.assertRaises(ValueError):validate_cert(db,bad)


if __name__ == "__main__":
    unittest.main()
