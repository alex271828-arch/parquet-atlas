"""Detailed map and realization check for exactly one exceptional sweep layer."""
import fcntl
import json
import sqlite3
from contextlib import closing
from pathlib import Path
from tempfile import NamedTemporaryFile

from flint import ctx

from parquet_rim10_exhaust import examine_map, initialize, record_map
from parquet_rim10_search import search


def _investigate(db, disk, issue, index, expected_marked, node_limit):
    if issue is None:
        _, audit = search(disk, node_limit=node_limit, on_closed=lambda fs: record_map(db, index, fs))
        if audit["search"].get("closed_leaves", 0):
            _, replay = search(disk, node_limit=node_limit, on_closed=lambda fs: examine_map(db, index, fs))
            if audit != replay:
                raise RuntimeError("The detailed map and geometry traversals disagree.")
    else:
        audit = {"search": {"nodes": 0, "closed_leaves": 0}, "rejections": {},
                 "unresolved_boundaries": [{"reason": issue}]}

    marked, recognized = db.execute("""
        SELECT COUNT(*), COALESCE(SUM(types.known), 0)
        FROM marks JOIN types ON types.id = marks.type
    """).fetchone()
    if marked > audit["search"].get("closed_leaves", 0):
        raise RuntimeError("More distinct marked maps than terminal leaves in detailed search.")
    if recognized > expected_marked or (not audit["unresolved_boundaries"] and recognized != expected_marked):
        raise RuntimeError(f"The detailed search recognized {recognized} marked family maps; expected {expected_marked}.")
    return {"angular_audit": audit, "angular_marked_maps": marked, "known_marked_types_found": recognized,
            "node_limit": node_limit}


def _report(db, settings, result):
    new, pending, excluded = [], [], []
    for outside, realized, infeasible, example in db.execute("""
            SELECT outside,realized,infeasible,example FROM types WHERE NOT known ORDER BY code
    """):
        if not example:
            raise RuntimeError("A detailed angular map lacks a worked comparison.")
        item = json.loads(example)
        item["outside_known_families_certified"] = bool(outside)
        if infeasible:
            excluded.append(item)
        elif outside and realized:
            new.append(item)
        else:
            pending.append(item)
    audit = result["angular_audit"]
    known, = db.execute("SELECT COUNT(*) FROM types WHERE known").fetchone()
    return {**settings, **result, "exhausted": not audit["unresolved_boundaries"] and not pending,
            "known_unmarked_types_found": known, "new_pp_types": new, "unverified_candidates": pending,
            "metrically_excluded_maps": excluded}


def detail_layer(path, rim, index, key, disk, issue, expected_marked, *, input_sha256, node_limit=None):
    """Store a transaction for this exact strip-and-bridge layer and return its detailed report.

    When interrupted before commit the next call repeats this layer. After commit it
    rebuilds the JSON from SQLite, including when interrupted between commit and publish.
    A larger traversal budget replaces a partial transaction atomically.
    """
    if node_limit is not None and node_limit < 1:
        raise ValueError("The detailed node limit must be positive.")
    if (disk is None) != (issue is not None):
        raise ValueError("An exceptional layer requires a framed disk or an initial gluing diagnostic.")
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    settings = {"format": "decagonal-detailed-layer-v1", "inputs_sha256": input_sha256,
                "rim": list(rim), "index": index, "strip_assignments": list(key[0]),
                "bridge_words": [list(word) for word in key[1]],
                "known_family_marked_types": expected_marked}
    with (path/".lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise ValueError(f"Another process is examining the exceptional layer in {path}.") from None
        with closing(sqlite3.connect(path/"maps.sqlite")) as db:
            initialize(db, settings)
            saved = db.execute("SELECT result FROM layers WHERE id=?", (index,)).fetchone()
            result = json.loads(saved[0]) if saved else None
            # A complete angular pass has no unexplored subtree to recover by raising a limit.
            if (result and result["angular_audit"]["unresolved_boundaries"] and result["node_limit"] is not None
                    and (node_limit is None or node_limit > result["node_limit"])):
                result = None
            if result is None:
                with db, ctx.workprec(192):
                    db.execute("BEGIN IMMEDIATE")
                    # The old budget may have visited a different prefix of the tree.
                    db.execute("DELETE FROM marks")
                    db.execute("DELETE FROM types")
                    raw = json.dumps(_investigate(db, disk, issue, index, expected_marked, node_limit))
                    db.execute("INSERT OR REPLACE INTO layers VALUES(?,?)", (index, raw))
                    result = json.loads(raw)
            report = _report(db, settings, result)
        with NamedTemporaryFile(mode="w", dir=path, delete=False) as tmp:
            json.dump(report, tmp, indent=2, allow_nan=False)
            tmp.write("\n")
        Path(tmp.name).replace(path/"detail.json")
    return report
