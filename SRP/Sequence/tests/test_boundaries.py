"""Stage interfaces and failed proofs."""

import ast
import json
import unittest
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from flint import arb

from srp.coordinates.arithmetic import expression
from srp.exact.algebraic import A
from srp.exact.roots import parse
from srp.maps import Map
from srp.swift.hinges import Surface, Unresolved
from srp.swift.isolation import Isolator
from srp.swift.swift import Route, decide, plan, route, stage_inputs

FACES = [[0, 1, 2], [1, 0, 3], [2, 1, 3], [0, 2, 3]]


class InterfaceTests(unittest.TestCase):
    def test_algebraic_cleanup_after_module_teardown(self):
        value = A(2).sqrt()
        with patch("srp.exact.algebraic.clear", None):
            value.__del__()
            self.assertIsNone(value.p)

    def test_nonfinite_pivot_does_not_choose_equations(self):
        # Four distance equations for the free apex of a square pyramid.
        base = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
        faces = [[0, 1, 2, 3]] + [[(i + 1) % 4, i, 4] for i in range(4)]
        system = Isolator(faces, dict(enumerate(base)))
        x = [arb(0.5), arb(0.5), arb(0.5).sqrt()]
        self.assertEqual(len(system._selection(x)), 3)
        # The coordinates are finite but the squared row norms overflow binary64.
        x[2] = arb("1e200")
        self.assertIsNone(system._selection(x))

    def test_route_boundaries(self):
        def shape(vertices, largest):
            return Map(None, "", "", tuple(range(vertices)), (tuple(range(largest)),))

        self.assertEqual(route(shape(64, 6), 0), Route.FOLDS)
        self.assertEqual(route(shape(63, 5), 1), Route.SIGNED)
        self.assertEqual(route(shape(64, 5), 1), Route.ANGLE)
        self.assertEqual(route(shape(62, 6), 1), Route.ANGLE)
        for k in [2, 3]:
            self.assertEqual(route(shape(12, 3), k), Route.SIGNED)
        self.assertEqual(route(shape(18, 4), 4), Route.UNSUPPORTED)

    def test_unresolved_never_becomes_empty(self):
        m = Map.read(json.dumps(FACES).encode())
        surface = Surface(m)
        identity = plan(surface)
        with patch("srp.swift.swift._search", side_effect=Unresolved("undecided")):
            result = decide(surface, identity)
        self.assertEqual(result["status"], "OPEN")
        self.assertFalse(result["global_search_complete"])
        self.assertIsNone(result["proper_count"])
        with patch(
            "srp.swift.swift._search",
            return_value=dict(
                status="EMPTY", global_search_complete=False, proper_count=0, realizations=[]
            ),
        ):
            with self.assertRaises(ArithmeticError):
                decide(surface, identity)

    def test_filter_handoff(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            f = root / "pass-03"
            f.mkdir()
            key = Map.read(json.dumps(FACES).encode()).candidate_id
            row = json.dumps({"faces": FACES, "3FDE": "3FDE1", "candidate_id": key}).encode()
            data = row + b"\n"
            (f / "3FDE.jsonl").write_bytes(data)
            stages = {}
            for stage in ("F", "FE", "FDE"):
                rec = dict(
                    stage=stage,
                    parents=1,
                    processed=1,
                    published=True,
                    retained=1,
                    reasons={"kept": 1},
                    excluded=0,
                    sha256=sha256(data).hexdigest(),
                )
                stages[stage] = rec
                (f / f"3{stage}.json").write_text(json.dumps(rec))
            summary = dict(
                census_run_id="run",
                complete=True,
                completed_through="FDE",
                pass_number=3,
                stages=stages,
            )
            (f / "summary.json").write_text(json.dumps(summary))
            inputs = stage_inputs(root, "3", root / "ok")
            self.assertEqual((inputs / "3FDE1.json").read_bytes(), row)
            self.assertEqual(
                json.loads((root / "ok/manifest.json").read_bytes())[0]["input_sha256"],
                sha256(row).hexdigest(),
            )
            (f / "3FDE.jsonl").write_bytes(row + b" \n")
            with self.assertRaisesRegex(ValueError, "changed"):
                stage_inputs(root, "3", root / "corrupt")
            self.assertFalse((root / "corrupt").exists())
            (f / "3FDE.jsonl").write_bytes(data)
            (f / "3FE.json").write_text(json.dumps(dict(stages["FE"], processed=0)))
            with self.assertRaisesRegex(ValueError, "3FE"):
                stage_inputs(root, "3", root / "incomplete")

    def test_exact_values_and_expression_language(self):
        root = A(2).sqrt()
        for x in (A(0), root, -root, A(1) / 7, root + A(5).sqrt()):
            self.assertEqual(parse(x.text()), x)
        for text in ("PolynomialRootIndexed(List(-2, 0, 1), 3)", "2.0", "sqrt(2)"):
            with self.assertRaises(ValueError):
                parse(text)
        self.assertEqual(expression("sqrt(3/4)**2", {}), expression("3/4", {}))
        for text in ("unknown", "f(2)", "a.real", "2**(1/3)"):
            with self.assertRaises(ValueError):
                expression(text, {})

    def test_stages_import_no_other_stage(self):
        from importlib.util import resolve_name

        root = Path(__file__).resolve().parents[1] / "srp"
        stages = {"census", "filter", "swift", "coordinates"}
        for path in root.rglob("*.py"):
            owner = path.relative_to(root).parts[0]
            package = ".".join(path.parent.relative_to(root.parent).parts)
            for node in ast.walk(ast.parse(path.read_text())):
                if isinstance(node, ast.Import):
                    names = [alias.name for alias in node.names]
                elif isinstance(node, ast.ImportFrom):
                    name = resolve_name("." * node.level + (node.module or ""), package)
                    names = [name + "." + alias.name for alias in node.names]
                else:
                    continue
                for name in names:
                    parts = name.split(".")
                    if parts[0] == "srp" and len(parts) > 1 and parts[1] in stages:
                        self.assertEqual(parts[1], owner, str(path))
