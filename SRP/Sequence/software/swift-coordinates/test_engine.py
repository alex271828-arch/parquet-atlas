"""End-to-end checks for explicit tables, orientation and resumable export."""

import json
import unittest
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

from atlas_api import A, parse_exact
from engine import generate, verify_explicit
from export import materialize, publish, render
from jobs import cached, compute, table_job
from main import prepare


def tetrahedron():
    # A regular tetrahedron in a right-handed unit-edge gauge.
    vertices = [
        (A(0), A(0), A(0)),
        (A(1), A(0), A(0)),
        (A(1) / 2, A(3).sqrt() / 2, A(0)),
        (A(1) / 2, A(3).sqrt() / 6, A(6).sqrt() / 3),
    ]
    body = {
        "id": 1,
        "interior_vertices": [],
        "vertex_order": list(range(4)),
        "coordinates": [[v.text() for v in row] for row in vertices],
    }
    return {
        "case": "sample",
        "candidate_id": "a" * 64,
        "input_sha256": "b" * 64,
        "k": 0,
        "status": "COMPLETE",
        "input_labels": list(range(4)),
        "proper_count": 1,
        "faces": [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]],
        "realizations": [body],
    }


class EngineTests(unittest.TestCase):
    def test_formula_identity_and_orientation(self):
        m = tetrahedron()
        b = m["realizations"][0]
        rows = [tuple(map(parse_exact, row)) for row in b["coordinates"]]
        table = generate(m["faces"], b)
        verify_explicit(table, rows)
        reflected = [(x, y, -z) for x, y, z in rows]
        with self.assertRaises(ArithmeticError):
            verify_explicit(table, reflected)
        table["vertices"][0]["coordinates"][0] = "999"
        with self.assertRaises(ArithmeticError):
            verify_explicit(table, rows)

    def test_nonunit(self):
        m = tetrahedron()
        b = m["realizations"][0]
        b["coordinates"][1][0] = "2"
        with self.assertRaisesRegex(ArithmeticError, "Nonunit"):
            generate(m["faces"], b)

    def test_resume_and_export(self):
        m = tetrahedron()
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            target = prepare(folder, [m], False)
            job = table_job(m, m["realizations"][0], target)
            t = compute(job)
            self.assertEqual(cached(job), t)
            self.assertEqual(prepare(folder, [m], True), target)
            self.assertIn("sample-1", render(t))
            self.assertEqual(publish(folder, materialize([m], {"sample-1": t}))["vertices"], 4)
            self.assertIn(
                "<math", (folder / "coordinates.html").read_text().replace("\\u003c", "<")
            )
            different = deepcopy(m)
            different["realizations"][0]["id"] = 2
            with self.assertRaises(ValueError):
                prepare(folder, [different], True)
            t["vertices"][0]["coordinates"][0] = "999"
            job[-1].write_text(json.dumps(t))
            with self.assertRaisesRegex(ValueError, "Corrupt"):
                cached(job)

    def test_empty_catalogue(self):
        m = dict(tetrahedron(), status="EMPTY", realizations=[], proper_count=0)
        with TemporaryDirectory() as tmp:
            stats = publish(Path(tmp), materialize([m], {}))
            self.assertEqual(stats["statuses"], {"EMPTY": 1})
            self.assertEqual(stats["realizations"], 0)
