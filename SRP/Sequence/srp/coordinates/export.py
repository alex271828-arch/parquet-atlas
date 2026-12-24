"""Publish exact tables, machine-readable indexes and an offline MathML viewer."""

import ast
import json
import math
import os
import re
from collections import Counter
from csv import DictWriter
from fractions import Fraction
from functools import lru_cache
from html import escape
from io import StringIO
from pathlib import Path
from tempfile import NamedTemporaryFile

from .inputs import SCHEMA, identifier


def atomic(path, data):
    path = Path(path)
    with NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            f.write(data)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    try:
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _pretty(text):
    return text.replace("sqrt(", "√(").replace("**", "^").replace("*", "·").replace("-", "−")


def _polynomial_text(c):
    terms = []
    for k, coeff in reversed(list(enumerate(c["coefficients"]))):
        if not coeff:
            continue
        sign = (" − " if terms else "−") if coeff < 0 else (" + " if terms else "")
        base = str(abs(coeff)) if not k or abs(coeff) != 1 else ""
        power = "" if not k else c["name"] + (f"^{k}" if k > 1 else "")
        terms.append(sign + base + power)
    return "".join(terms)


def render(t):
    lines = [f"{t['identifier']}  ·  unit edge  ·  {t['vertex_count']} vertices"]
    for c in t["constants"]:
        if c.get("kind") == "root":
            name = c["name"]
            interval = c.get("isolating_interval")
            condition = (
                f"{interval[0]} < {name} < {interval[1]}"
                if interval
                else f"FLINT root {c['flint_root_index']}"
            )
            lines.append(f"{name} ≈ {c['approximate']:.12g},  {condition}")
            lines.append(_polynomial_text(c) + " = 0")
        elif c.get("kind") == "isolated_real_system":
            lines.append(c["definition"])
            lines.extend(_pretty(e) + " = 0" for e in c["equations"])
            lines.extend(
                f"|{x} − ({v})| ≤ {c['radius']}" for x, v in zip(c["names"], c["center"])
            )
        else:
            lines.append(c["name"] + " = " + _pretty(c["expression"]))
    lines.append("Vertex   (x, y, z)")
    for v in t["vertices"]:
        label = t["input_labels"][v["label"]]
        lines.append(f"{label!s:>6}   (" + ", ".join(map(_pretty, v["coordinates"])) + ")")
    return "\n".join(lines)


def materialize(maps, tables):
    result = []
    for m in maps:
        entries = [tables[identifier(m, b)] for b in m["realizations"]]
        counts = [len(t["interior_vertices"]) for t in entries]
        if counts != sorted(counts) or len(entries) != m["proper_count"]:
            raise ValueError(f"Incorrect realization order or count on {m['case']}")
        for b, t in zip(m["realizations"], entries):
            if (
                t["swift_id"] != b["id"]
                or t["candidate_id"] != m["candidate_id"]
                or not t["exact"]
                or not t["unit_edge"]
                or t["vertex_count"] != len(m["input_labels"])
                or [v["label"] for v in t["vertices"]] != list(range(t["vertex_count"]))
                or any(len(v["coordinates"]) != 3 for v in t["vertices"])
            ):
                raise ValueError(f"Invalid result for {t['identifier']}")
        result.append(dict(m, realizations=entries))
    return result


MATHML = '<math xmlns="http://www.w3.org/1998/Math/MathML">'
_ADD, _MULT, _SIGN, _POWER, _ATOM = range(5)


def _row(*parts):
    return parts[0] if len(parts) == 1 else "<mrow>" + "".join(parts) + "</mrow>"


def _op(text):
    return "<mo>" + escape(text) + "</mo>"


def _fence(left, inside, right):
    return _row(_op(left), inside, _op(right))


def _number(text):
    return "<mn>" + escape(str(text)) + "</mn>"


def _power(base, exponent):
    return "<msup>" + base + exponent + "</msup>"


def _math(markup, *, displayed=False):
    # A standalone equation has room for full-size numerators and radicals.
    opening = MATHML[:-1] + ' displaystyle="true">' if displayed else MATHML
    return opening + markup + "</math>"


def _symbol(name):
    if not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", name):
        raise ValueError(f"Invalid algebraic symbol {name!r}")
    indexed = re.fullmatch(r"([A-Za-z]+)([0-9]+)([A-Za-z]*)", name)
    if indexed:
        base, index, component = indexed.groups()
        sub = _number(index)
        if component:
            sub = _row(sub, _op(","), "<mi>" + component + "</mi>")
        return "<msub><mi>" + base + "</mi>" + sub + "</msub>"
    return "<mi>" + name + "</mi>"


def _rational(value):
    value = Fraction(value)
    magnitude = _number(abs(value.numerator))
    if value.denominator != 1:
        magnitude = "<mfrac>" + magnitude + _number(value.denominator) + "</mfrac>"
    return _row(_op("−"), magnitude) if value < 0 else magnitude


def _decimal(text):
    """Typeset exact decimal digits, including scientific notation."""
    match = re.fullmatch(r"([+-]?)(\d+(?:\.\d*)?|\.\d+)(?:[eE]([+-]?\d+))?", text)
    if not match:
        raise ValueError(f"Invalid decimal {text!r}")
    sign, mantissa, exponent = match.groups()
    number = _number(mantissa)
    if exponent is not None:
        number = _row(number, _op("×"), _power(_number(10), _rational(int(exponent))))
    return _row(_op("−"), number) if sign == "-" else number


def _group(form, precedence):
    markup, level = form
    return _fence("(", markup, ")") if level < precedence else markup


def _unsigned(node):
    negative = False
    while isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        negative ^= isinstance(node.op, ast.USub)
        node = node.operand
    return negative, node


def _infix(node):
    if isinstance(node, ast.Name):
        return _symbol(node.id), _ATOM
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return _number(node.value), _ATOM
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        negative, inner = _unsigned(node)
        form = _infix(inner)
        return (_row(_op("−"), _group(form, _SIGN)), _SIGN) if negative else form
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "sqrt"
        and len(node.args) == 1
        and not node.keywords
    ):
        value = _infix(node.args[0])[0]
        return "<msqrt>" + value + "</msqrt>", _ATOM
    if not isinstance(node, ast.BinOp):
        raise ValueError(f"Unsupported expression in coordinate presentation: {ast.dump(node)}")

    if isinstance(node.op, ast.Div):
        ln, left = _unsigned(node.left)
        rn, right = _unsigned(node.right)
        frac = "<mfrac>" + _infix(left)[0] + _infix(right)[0] + "</mfrac>"
        return (_row(_op("−"), frac), _SIGN) if ln != rn else (frac, _ATOM)
    if isinstance(node.op, ast.Pow):
        base = _infix(node.left)
        # (a**b)**c and a**(b**c) have different meanings.
        markup = _group(base, _ATOM)
        return _power(markup, _infix(node.right)[0]), _POWER
    if isinstance(node.op, (ast.Add, ast.Sub)):
        negative, right = _unsigned(node.right)
        subtract = isinstance(node.op, ast.Sub) != negative
        lhs = _infix(node.left)[0]
        rhs = _infix(right)
        return _row(
            lhs, _op("−" if subtract else "+"), _group(rhs, _MULT if subtract else _ADD)
        ), _ADD
    if isinstance(node.op, ast.Mult):
        left, right = _infix(node.left), _infix(node.right)
        # A visible dot avoids a second number looking like additional digits.
        times = _op("·") if isinstance(node.right, ast.Constant) else _op("⁢")
        lhs = _group(left, _MULT)
        rhs = _fence("(", right[0], ")") if right[1] == _SIGN else _group(right, _MULT)
        return _row(lhs, times, rhs), _MULT
    raise ValueError(f"Unsupported arithmetic in coordinate presentation: {ast.dump(node)}")


@lru_cache(maxsize=16384)
def _expression(text):
    text = text.strip()
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError as exc:
        raise ValueError(f"Invalid coordinate expression {text!r}") from exc
    return _infix(tree.body)[0]


def expression_mathml(text):
    """One standalone inline MathML expression, suitable for an x, y or z cell."""
    return _math(_expression(str(text)))


def _polynomial(coefficients, variable):
    """Coefficients in the script schema are ordered by ascending power."""
    terms = []
    for degree in range(len(coefficients) - 1, -1, -1):
        coefficient = Fraction(coefficients[degree])
        if not coefficient:
            continue
        if coefficient < 0 or terms:
            terms.append(_op("−" if coefficient < 0 else "+"))
        if not degree:
            terms.append(_rational(abs(coefficient)))
            continue
        if abs(coefficient) != 1:
            terms.extend((_rational(abs(coefficient)), _op("⁢")))
        terms.append(_power(variable, _number(degree)) if degree > 1 else variable)
    if not terms:
        raise ValueError("Zero cannot serve as a defining polynomial")
    return _row(*terms)


def _line(*parts):
    return '<p class="coord-equation">' + _math(_row(*parts), displayed=True) + "</p>"


def _root(record):
    name = _symbol(record["name"])
    approx = float(record["approximate"])
    if not math.isfinite(approx):
        raise ValueError("Nonfinite algebraic root approximation")
    selection = [name, _op("≈"), _decimal(format(approx, ".12g"))]
    interval = record.get("isolating_interval")
    if interval:
        lo, hi = map(Fraction, interval)
        if not lo < hi:
            raise ValueError("An isolating interval must have increasing endpoints")
        selection.extend(
            (
                _op(","),
                '<mspace width=".6em"/>',
                _rational(lo),
                _op("<"),
                name,
                _op("<"),
                _rational(hi),
            )
        )
    lines = [
        _line(*selection),
        _line(_polynomial(record["coefficients"], name), _op("="), _number(0)),
    ]
    if not interval:
        lines.append("<p>FLINT root index " + str(int(record["flint_root_index"])) + ".</p>")
    return '<div class="coord-root">' + "".join(lines) + "</div>"


def _isolated_system(record):
    names = record["names"]
    centres = record["center"]
    if len(names) != len(centres):
        raise ValueError("Number of box centres differs from the number of unknowns")
    radius = Fraction(record["radius"])
    if radius <= 0:
        raise ValueError("Expected a positive box radius")
    equations = "".join(
        _line(_expression(eq), _op("="), _number(0)) for eq in record["equations"]
    )
    inequalities = []
    for name, centre in zip(names, centres):
        centre = Fraction(centre)
        delta = _symbol(name)
        if centre:
            delta = _row(delta, _op("+" if centre < 0 else "−"), _rational(abs(centre)))
        inequalities.append(_line(_fence("|", delta, "|"), _op("≤"), "<mi>ρ</mi>"))
    return (
        '<div class="coord-system"><p>The parameters are the unique real solution '
        "of this system in the indicated closed box.</p>"
        '<details class="coord-system-details"><summary>Equations and isolating box</summary>'
        + equations
        + "<p>Box radius</p>"
        + _line("<mi>ρ</mi>", _op("="), _rational(radius))
        + "".join(inequalities)
        + "</details></div>"
    )


def definitions_html(constants):
    """Typeset all shared constants in their original dependency order.

    Higher-degree roots use the named variable directly in their polynomial
    equations. Closed rational boxes retain the exact radius and each centre.
    """
    blocks = []
    for constant in constants:
        kind = constant.get("kind")
        if kind == "root":
            blocks.append(_root(constant))
        elif kind == "isolated_real_system":
            blocks.append(_isolated_system(constant))
        else:
            blocks.append(
                _line(_symbol(constant["name"]), _op("="), _expression(constant["expression"]))
            )
    return "".join(blocks)


def _viewer(tables):
    # Intern MathML cells once. Most rows use only symbols and small fractions.
    cells = {}
    names = []
    rows = []

    def cell(v):
        if v not in cells:
            cells[v] = len(names)
            names.append(expression_mathml(v))
        return cells[v]

    for t in tables:
        rows.append(
            {
                "id": t["identifier"],
                "case": t["case"],
                "local": t["swift_id"],
                "interior": len(t["interior_vertices"]),
                "frame": t["frame"]["name"],
                "defs": definitions_html(t["constants"]),
                "xyz": [[cell(v) for v in p["coordinates"]] for p in t["vertices"]],
                "labels": t["input_labels"],
                "joint": t["quality"] == "exact-implicit",
            }
        )
    data = json.dumps({"cells": names, "rows": rows}, separators=(",", ":"), ensure_ascii=False)
    template = Path(__file__).with_name("viewer.html").read_text()
    return template.replace("<!--TABLES-->", data.replace("<", "\\u003c"))


def _csv(rows, fields):
    stream = StringIO(newline="")
    writer = DictWriter(stream, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def documents(records):
    """Canonical contents for publication and bytewise export checks."""
    positive = [m for m in records if m["realizations"]]
    tables = [t for m in positive for t in m["realizations"]]
    stats = Counter(t["source"] for t in tables)
    root_counts = Counter(
        sum(c.get("kind") == "root" for c in t["constants"])
        for t in tables
        if t["quality"] == "exact"
    )
    summary = {
        "schema": SCHEMA,
        "maps": len(records),
        "statuses": dict(Counter(m["status"] for m in records)),
        "realizations": len(tables),
        "vertices": sum(t["vertex_count"] for t in tables),
        "direct": stats["swift"],
        "recognized": stats["recognized"],
        "joint": stats["isolated"],
        "explicit": sum(root_counts.values()),
        "explicit_by_root_count": dict(sorted(root_counts.items())),
        "joint_ids": [t["identifier"] for t in tables if t["quality"] == "exact-implicit"],
    }
    if summary["explicit"] + summary["joint"] != len(tables):
        raise ArithmeticError("Unaccounted tables")

    def index():
        for t in tables:
            yield dict(
                t,
                interior_count=len(t["interior_vertices"]),
                roots=sum(c.get("kind") == "root" for c in t["constants"]),
                file=f"tables/{t['identifier']}.json",
            )

    columns = ["case", "candidate_id", "input_sha256", "k", "status", "proper_count"]
    fields = [
        "case",
        "candidate_id",
        "swift_id",
        "identifier",
        "interior_count",
        "vertex_count",
        "quality",
        "source",
        "roots",
        "file",
    ]
    return summary, {
        "catalogue.csv": _csv(records, columns),
        "realizations.csv": _csv(index(), fields),
        "coordinates.json": json.dumps(positive, indent=2, allow_nan=False) + "\n",
        "coordinates.html": _viewer(tables),
        "summary.json": json.dumps(summary, indent=2) + "\n",
    }


def publish(folder, records):
    summary, files = documents(records)
    for name, text in files.items():
        atomic(folder / name, text)
    return summary
