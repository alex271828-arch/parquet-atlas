"""Discovery export regression with a real n=8 control outside the n=10 baseline."""
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path

from flint import ctx

from parquet_f_cap_witnesses import cross, dot, sub
from parquet_mixed_chains import REAL
from parquet_rim8_frames import unit
from parquet_rim10_exhaust import initialize, layer_search, previous_types, write_report
from parquet_rim10_search import digest
from parquet_rim10_search_topology import map_code
from parquet_sixty_ncap_witnesses import truncated_model


class DiscoveryExport(unittest.TestCase):
    def test_missing_octagon(self):
        with ctx.workprec(192), tempfile.TemporaryDirectory() as folder:
            points, faces = truncated_model(8)
            missing = next(i for i,(_,w) in enumerate(faces) if len(w)==8)
            disk = []
            for i,(ring,word) in enumerate(faces):
                if i == missing:
                    continue
                a,b,c = (points[v] for v in ring[:3])
                normal = unit(cross(sub(b,a),sub(c,a)))
                if REAL.lt(dot(normal,a),0):
                    ring,word = ring[::-1],word[::-1]
                    normal = tuple(-v for v in normal)
                directions = tuple(unit(sub(points[b],points[a])) for a,b in zip(ring,ring[1:]+ring[:1]))
                disk.append((tuple(ring),tuple(word),normal,directions))
            with sqlite3.connect(":memory:") as db:
                initialize(db, {"fixture":"missing octagon"})
                key = (0,0,0), ((),(),())
                row = layer_search(db,1,key,disk,None,expected=0,node_limit=None,check_maps=True)
                self.assertTrue(row["angular_exhausted"])
                db.execute("INSERT INTO layers VALUES(?,?)", (1,json.dumps(row)))
                path = Path(folder)/"first.json"
                report = write_report(db,path,("n=8 control",),None,1,1)
                item, = report["new_pp_types"]
                self.assertEqual(item["unmarked_map_sha256"],digest(map_code(faces,None)))
                self.assertEqual(item["realization"]["status"],"realized")
                self.assertEqual(len(item["realization"]["vertices"]),len(points))
                self.assertFalse(report["unverified_candidates"])
                second = write_report(db,Path(folder)/"second.json",("n=8 control",),None,1,1,
                                      previous_types([path]),[path])
                self.assertEqual(second["new_pp_types"],[])
                self.assertEqual(len(second["previously_reported_pp_types"]),1)


if __name__ == "__main__":
    unittest.main()
