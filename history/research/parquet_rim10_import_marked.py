"""Credit completed classical marked-map layers from a single-rim report and database.

The original traversal enumerated full canonical marked maps. When every branch
closed and the distinct marked cardinality was exactly the independent marked
family bound, that equality already proved exhaustion. These certificates do
not contain, assume or reconstruct a raw oriented leaf count.
"""
import hashlib
import json
import sqlite3
import zlib
from contextlib import closing
from pathlib import Path

from parquet_rim10_exhaust import BASELINE
from parquet_rim10_sweep_merge import _prefer, _stored
from parquet_rim10_sweep_store import canonical, classical_signature, rim_name, store_cert, validate_cert


def import_checkpoint(db, directory, stamp):
    """Validate and import a closed classical rim. The caller commits the destination."""
    path = Path(directory)
    raw_report = (path / "report.json").read_bytes()
    report = json.loads(raw_report)
    if (report["novelty_baseline"] != BASELINE or report["strip_filter"] is not None
            or not all(report[k] is True for k in ("whole_rim_exhausted", "selected_pp_classification_complete",
                                                   "angular_search_exhausted_for_selection"))
            or any(report[k] for k in ("new_pp_types", "previously_reported_pp_types", "unverified_candidates",
                                       "metrically_excluded_maps", "new_pp_type_count"))):
        raise ValueError(f"{path} is not a complete known-family-only rim report")
    rim = report["rim"]
    planned = {index:(layer_id, strips, bridges, json.loads(counts)) for layer_id,index,strips,bridges,counts
               in db.execute("SELECT id,idx,strips,bridges,counts FROM plan WHERE rim=?", (rim_name(rim),))}
    if (not planned or any(report[k] != len(planned) for k in ("first_layers_on_rim", "first_layers_selected",
                                                               "first_layers_visited"))
            or len(report["layers"]) != len(planned) or {r["index"] for r in report["layers"]} != planned.keys()):
        raise ValueError(f"{path}: incomplete or inconsistent first-layer inventory")

    proofs = []
    report_digest = hashlib.sha256(raw_report).hexdigest()
    with closing(sqlite3.connect((path/"search.sqlite").resolve().as_uri()+"?mode=ro",uri=True)) as src:
        src.execute("BEGIN")  # one consistent source snapshot
        config = json.loads(src.execute("SELECT value FROM settings WHERE id=1").fetchone()[0])
        if (config["rim"] != rim or config["strip_filter"] is not None
                or config["inputs_sha256"] != classical_signature()):
            raise ValueError(f"{path}: incompatible classical census inputs")
        source_rows = {i:json.loads(raw) for i,raw in src.execute("SELECT id,result FROM layers")}
        if src.execute("PRAGMA foreign_key_check").fetchone():
            raise ValueError(f"{path}: invalid source mark-to-type references")
        n,clean = src.execute("""SELECT COUNT(*), SUM(known=1 AND outside=0 AND realized=0 AND infeasible=0
                                 AND example IS NULL) FROM types""").fetchone()
        if (source_rows != {r["index"]:r for r in report["layers"]} or clean != n
                or report["known_unmarked_types_found"] != n or report["certified_unmarked_pp_types_found"] != n):
            raise ValueError(f"{path}: map database and published report disagree")
        if set(i for i, in src.execute("SELECT DISTINCT layer FROM marks")) != planned.keys():
            raise ValueError(f"{path}: unaccounted marked-map layer")

        for index,row in source_rows.items():
            layer_id,strips,bridges,counts = planned[index]
            if canonical(row["strip_assignments"]) != strips or canonical(row["bridge_words"]) != bridges:
                raise ValueError(f"{path}: changed strip or bridge words in layer {index}")
            # Hash the uncompressed canonical dart tables so the evidence is
            # independent of compression libraries and SQLite storage order.
            digests = set()
            for packed, in src.execute("SELECT code FROM marks WHERE layer=?", (index,)):
                h = hashlib.sha256(zlib.decompress(packed)).digest()
                if h in digests:
                    raise ValueError(f"{path}: duplicate marked map in layer {index}")
                digests.add(h)
            proof = {"input_sha256": stamp, "layer_id": layer_id, "rim": rim, "index": index,
                     "strip_assignments": row["strip_assignments"], "bridge_words": row["bridge_words"],
                     "family": counts, "status":"certified", "method":"classical_marked",
                     "classical_audit":{"source_inputs_sha256":config["inputs_sha256"],"report_sha256":report_digest,
                                        "marked_map_set_sha256":hashlib.sha256(b"".join(sorted(digests))).hexdigest(),
                                        "distinct_marked_maps":len(digests), "known_marked_maps":len(digests),
                                        "layer":row}}
            validate_cert(db,proof)
            proofs.append(proof)
    changes = 0
    for proof in proofs:
        old = db.execute("SELECT id,status,cert,sha,has_new FROM results WHERE id=?",(proof["layer_id"],)).fetchone()
        if old and not _prefer(_stored(db,old),proof):
            continue
        store_cert(db,proof)
        changes += 1
    return changes
