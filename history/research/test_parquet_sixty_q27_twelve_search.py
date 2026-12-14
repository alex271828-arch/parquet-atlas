"""Exact arithmetic and resumability controls for the all-flags twelve-word run."""
from contextlib import closing
from fractions import Fraction
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from parquet_sixty_q27_core_bounds import curvature
from parquet_sixty_q27_core_generator import _apply, initial
from parquet_sixty_q27_core_search import packed, save_result
import parquet_sixty_q27_three_triangle_allflag_search as previous
from parquet_sixty_q27_three_triangle_rim_filter import _read_patterns
from parquet_sixty_q27_three_triangle_rim_filter_control import collar
from parquet_sixty_q27_twelve_search import LABELS, MAX_FACES, explore, menu, migrate, rim_ok, status


BASE = Path(__file__).resolve().parents[1] / 'output/parquet-sixty-single-quad/q27-core-search'


class TwelveWordTests(unittest.TestCase):
    def test_global_facet_budget(self):
        # For the vertices outside the marked triangle, each pentagonal
        # corner pays one quarter of a unit in the Euler face bound.
        for degree in (3, 4, 5):
            for star in combinations_with_replacement(LABELS, degree):
                delta = curvature(star)
                if delta > 0:
                    self.assertGreaterEqual(60*delta - (Fraction(degree, 2) - 1),
                                            Fraction(star.count(5), 4))
        # The three distinct pentagons across the three edges of the seed
        # require 15 incidences. Exactly six are used by its three Q sites.
        remaining = 2 - 3*curvature((3, 5, 3, 5))
        self.assertEqual(int(2 + 3 + 60*remaining - Fraction(15-6, 4)), MAX_FACES)
        self.assertEqual(MAX_FACES, 110)
        self.assertEqual(len(menu(MAX_FACES)), 20)

    def test_all_rim_flags(self):
        flags = [(p, rim_ok(collar(p))) for p in _read_patterns()]
        self.assertEqual(len(flags), 54)
        self.assertEqual(sum(ok for _, ok in flags), 51)
        for p, ok in flags:
            self.assertEqual(ok, all(7 not in entry for edge in p for entry in edge))

    def test_positive_subtree_after_partial_migration(self):
        route = json.loads((BASE / 'positive-control/prefix.json').read_text())
        state = initial()
        for action, value in route:
            state = _apply(state, (action, tuple(value) if action == 'face' else value))
        full_nodes, nothing, full_leaves = previous.explore((packed(state), 1000, MAX_FACES, 60))
        self.assertFalse(nothing)
        self.assertEqual((full_nodes, len(full_leaves)), (26, 2))
        with TemporaryDirectory() as folder:
            old, new = [Path(folder) / f'{name}.sqlite' for name in ('before', 'after')]
            with closing(sqlite3.connect(old)) as db:
                previous.initialize_patch(db, MAX_FACES)
                # A previously pruned full queue at just one archived exterior.
                with db:
                    db.execute('UPDATE queue SET state=?', (packed(state),))
                first = previous.explore((packed(state), 9, MAX_FACES, 60))
                save_result(db, 1, first)
            report = migrate(old, new)
            self.assertEqual(report['inherited_nodes'], 9)
            with closing(sqlite3.connect(new)) as db:
                while row := db.execute('SELECT id,state FROM queue ORDER BY id DESC LIMIT 1').fetchone():
                    root, blob = row
                    save_result(db, root, explore((blob, 4, MAX_FACES, max(LABELS))))
                self.assertTrue(status(db)['combinatorially_exhausted'])
                codes = dict(db.execute('SELECT hash,code FROM cores'))
                self.assertEqual(codes, dict(full_leaves))
                self.assertEqual(db.execute('SELECT leaves FROM run').fetchone()[0], len(full_leaves))
            with closing(sqlite3.connect(old)) as db:
                self.assertEqual(db.execute('SELECT nodes FROM run').fetchone()[0], 9)


if __name__ == '__main__':
    unittest.main()
