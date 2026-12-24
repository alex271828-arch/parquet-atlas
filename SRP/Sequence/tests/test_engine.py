"""End-to-end checks for explicit tables, orientation and resumable export."""

import json
import unittest
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import ctx

from srp.coordinates.arithmetic import constant_values, symbols_for
from srp.coordinates.audit import check
from srp.coordinates.engine import compute, generate, prepare, run, verify_explicit
from srp.coordinates.export import materialize, publish, render
from srp.coordinates.inputs import cached, read_maps, table_job
from srp.exact.algebraic import A
from srp.exact.roots import parse as parse_exact
from srp.maps import Map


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
    def test_constant_names_and_indexed_roots(self):
        root = dict(name="q", kind="root", coefficients=[-2, 0, 0, 1], flint_root_index=1)
        table = {"constants": [root]}
        names = symbols_for(table)
        with ctx.workprec(384):
            q = constant_values(table, names, exact=False)["q"]
            self.assertTrue(q > 1 and q < 2 and 2 in q**3)
        table["constants"].append(dict(name="q", expression="1"))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            symbols_for(table)

    def test_export_audit(self):
        # Exercise the complete file interface on a single labelled map.
        with TemporaryDirectory() as tmp:
            source = Path(tmp)
            out = source / "out"
            (source / "inputs").mkdir()
            (source / "results").mkdir()
            m = tetrahedron()
            raw = json.dumps(dict(case=m["case"], faces=m.pop("faces"))).encode()
            original = Map.read(raw)
            (source / "inputs/sample.json").write_bytes(raw)
            m["realizations"][0].update(proper_embedding=True, kernel_nonempty=True)
            m.update(
                candidate_id=original.candidate_id,
                input_sha256=original.input_sha256,
                schema="universal-swift-v1",
                unit_edge_length=1,
                global_search_complete=True,
            )
            (source / "results/sample.json").write_text(json.dumps(m))
            maps = list(read_maps(source))
            folder = prepare(out, maps, False)
            job = table_job(maps[0], maps[0]["realizations"][0], folder)
            publish(out, materialize(maps, run([job], 1)))
            self.assertEqual(check(source, out)["pairs"], 6)
            for name in (
                "catalogue.csv",
                "realizations.csv",
                "coordinates.json",
                "coordinates.html",
                "summary.json",
            ):
                with self.subTest(name=name):
                    path = out / name
                    saved = path.read_bytes()
                    path.write_bytes(saved + b"extra")
                    with self.assertRaisesRegex(ValueError, "mismatch"):
                        check(source, out)
                    path.write_bytes(saved)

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
        b["coordinates"][1][0] = A(2).text()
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
