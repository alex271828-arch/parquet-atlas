import tempfile
import unittest
from pathlib import Path

from parquet_sixty_b9_batch_store import Store, pack
from parquet_sixty_b9_remote_store import CloudStore


class CloudClaimTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.stores = []
        for cls in (Store, CloudStore):
            store = cls(Path(directory.name) / cls.__name__, layers=())
            self.addCleanup(store.db.close)
            self.stores.append(store)
            groups = [("metric", "air"), ("angular", "air"), ("metric", "pro"),
                      ("angular", "pro"), ("angular", "air"), ("angular", "pro")]
            for i, (kind, home) in enumerate(groups):
                store.db.execute(
                    """INSERT INTO tasks(key,kind,layer,rev,route,root,home,input)
                       VALUES (?,?,?,?,?,?,?,?)""",
                    (str(i), kind, 7, i % 2, f"[{i}]", "root", home,
                     pack([i]) if kind == "metric" else None),
                )

    def compare_claims(self, machine, count, owner, expected):
        batches = [store.claim(machine, count, owner) for store in self.stores]
        for batch in batches:
            self.assertEqual([item["key"] for item in batch], list(expected))
            self.assertEqual(len({item["token"] for item in batch}), len(batch))
        payloads = [[{k: v for k, v in item.items() if k != "token"} for item in batch]
                    for batch in batches]
        self.assertEqual(*payloads)
        return batches

    def test_priority_locality_repeats_and_empty(self):
        self.compare_claims("pro", 3, "first", ["3", "5", "1"])
        self.compare_claims("pro", 1, "first", ["4"])
        self.compare_claims("air", 128, "second", ["0", "2"])
        self.compare_claims("air", 1, "third", [])
        for store in self.stores:
            store.release("first")
        self.compare_claims("air", 3, "third", ["1", "4", "3"])
        self.compare_claims("pro", 5, "fourth", ["5"])

    def test_expiry_stale_tokens_and_commit(self):
        old_batches = self.compare_claims("air", 3, "first", ["1", "4", "3"])
        for store in self.stores:
            store.db.execute("UPDATE tasks SET expiry=0 WHERE key='3'")
        replacements = self.compare_claims("pro", 2, "second", ["3", "5"])
        for store, old, new in zip(self.stores, old_batches, replacements):
            self.assertNotEqual(old[2]["token"], new[0]["token"])
            self.assertFalse(store.finish("3", old[2]["token"], {}))
            result = dict(layer=7, reverse=True, prefix=[3], pending=[], maps={})
            self.assertTrue(store.finish("3", new[0]["token"], result))
            self.assertFalse(store.finish("3", new[0]["token"], result))
        self.compare_claims("pro", 128, "third", ["2", "0"])
        self.compare_claims("air", 1, "last", [])

    def test_invalid_claims(self):
        for store in self.stores:
            for machine, count in (("cloud", 1), ("pro", 0), ("air", 129)):
                with self.assertRaises(ValueError):
                    store.claim(machine, count, "invalid")
        self.compare_claims("pro", 128, "all", ["3", "5", "1", "4", "2", "0"])


if __name__ == "__main__":
    unittest.main()
