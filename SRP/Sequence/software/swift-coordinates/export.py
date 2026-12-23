"""Assemble the catalogue and typeset exact tables in stable realization order."""

import json
import sys
from collections import Counter
from csv import DictWriter
from io import StringIO
from pathlib import Path

from jobs import VERSION, atomic, identifier

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "srp-coordinates"))
from atlas_math import definitions_html, expression_mathml

HERE = Path(__file__).resolve().parent


def _pretty(text):
    return text.replace("sqrt(", "√(").replace("**", "^").replace("*", "·").replace("-", "−")


def _polynomial(c):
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
    local = f"{t['case']}-{t['swift_id']}"
    lines = [
        t["identifier"]
        + (f"  ·  {local}" if t["identifier"] != local else "")
        + f"  ·  unit edge  ·  {t['vertex_count']} vertices"
    ]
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
            lines.append(_polynomial(c) + " = 0")
        elif c.get("kind") == "isolated_real_system":
            lines.append(c["definition"])
            lines.extend(_pretty(e) + " = 0" for e in c["equations"])
            lines.extend(f"|{x} − ({v})| ≤ {c['radius']}" for x, v in zip(c["names"], c["center"]))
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
                "atlas": t.get("to_atlas_labels"),
                "joint": t["quality"] == "exact-implicit",
            }
        )
    data = json.dumps({"cells": names, "rows": rows}, separators=(",", ":"), ensure_ascii=False)
    return (HERE / "viewer.html").read_text().replace("<!--TABLES-->", data.replace("<", "\\u003c"))


def _csv(rows, fields):
    stream = StringIO(newline="")
    writer = DictWriter(stream, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()


def publish(folder, records):
    positive = [m for m in records if m["realizations"]]
    tables = [t for m in positive for t in m["realizations"]]
    stats = Counter(t["source"] for t in tables)
    root_counts = Counter(
        sum(c.get("kind") == "root" for c in t["constants"])
        for t in tables
        if t["quality"] == "exact"
    )
    summary = {
        "schema": VERSION,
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
                file=f"tables/{t['case']}-{t['swift_id']}.json",
            )

    atomic(
        folder / "catalogue.csv",
        _csv(records, ["case", "candidate_id", "input_sha256", "k", "status", "proper_count"]),
    )
    atomic(
        folder / "realizations.csv",
        _csv(
            index(),
            [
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
            ],
        ),
    )
    atomic(folder / "coordinates.json", json.dumps(positive, indent=2, allow_nan=False) + "\n")
    atomic(folder / "coordinates.html", _viewer(tables))
    atomic(folder / "summary.json", json.dumps(summary, indent=2) + "\n")
    return summary
