"""Combine compatible count-first sweep databases, preserving their layer evidence."""
import hashlib
import json
import sqlite3
from contextlib import closing
from pathlib import Path

from parquet_rim10_search_topology import map_code
from parquet_rim10_sweep_store import store_cert, validate_cert


def _stored(db, row):
    """Check both the saved bytes and the mathematical meaning of the certificate."""
    layer_id, status, raw, fingerprint, has_new = row
    if not isinstance(raw, str) or hashlib.sha256(raw.encode()).hexdigest() != fingerprint:
        raise ValueError(f"Invalid certificate checksum in layer {layer_id}")
    cert = json.loads(raw)
    if (cert["layer_id"] != layer_id or cert["status"] != status or
            has_new != int(bool((cert.get("detail") or {}).get("new_pp_types")))):
        raise ValueError(f"Stored summary disagrees with the certificate for layer {layer_id}")
    validate_cert(db, cert)
    return cert


def _maps(cert, field):
    # Distinct witnesses can realize the same unmarked angular map. Full
    # canonical dart tables decide equality, independent of witness coordinates.
    return {map_code([(f["vertices"],f["corner_labels"]) for f in m["facets"]], seed=None)
            for m in (cert.get("detail") or {}).get(field, [])}


def _prefer(old, new):
    """Return true only for an upgrade; disagreeing final conclusions are errors."""
    layer = old["layer_id"]
    old_status, new_status = old["status"], new["status"]
    if "classical_marked" in (old.get("method"),new.get("method")):
        # Classical evidence counts distinct marked maps, never raw leaves.
        if old.get("method") == new.get("method"):
            if old["classical_audit"]["marked_map_set_sha256"] != new["classical_audit"]["marked_map_set_sha256"]:
                raise ValueError(f"Conflicting classical map sets for layer {layer}")
            return False
        other = new if old.get("method") == "classical_marked" else old
        target = other["family"]
        a = other["count_audit"]
        detail = other.get("detail") or {}
        if (other["status"] == "audit_error" or other.get("count_error") or
                (not a["unresolved_boundaries"] and a["search"]["closed_leaves"] < target["oriented"]) or
                detail.get("angular_marked_maps",0) > target["marked"] or
                any(detail.get(k) for k in ("new_pp_types","unverified_candidates","metrically_excluded_maps"))):
            raise ValueError(f"Evidence contradicts classical marked-map exhaustion for layer {layer}")
        return new.get("method") == "classical_marked" and old_status != "certified"
    a, b = old["count_audit"], new["count_audit"]
    if not a["unresolved_boundaries"] and not b["unresolved_boundaries"]:
        if a["search"]["closed_leaves"] != b["search"]["closed_leaves"]:
            raise ValueError(f"Conflicting complete angular counts for layer {layer}")
    if old_status == "needs_detail" or new_status == "needs_detail":
        return old_status == "needs_detail" and new_status != "needs_detail"

    old_new, new_new = (_maps(c, "new_pp_types") for c in (old, new))
    old_bad, new_bad = (_maps(c, "metrically_excluded_maps") for c in (old, new))
    old_seen = old_new | old_bad | _maps(old, "unverified_candidates")
    new_seen = new_new | new_bad | _maps(new, "unverified_candidates")
    if (old_new & new_bad) or (new_new & old_bad):
        raise ValueError(f"Conflicting positive and infeasible maps for layer {layer}")
    if old_status == "audit_error" or new_status == "audit_error":
        if old_status != new_status or (old_new, old_bad) != (new_new, new_bad):
            raise ValueError(f"Contradictory audit evidence for layer {layer}")
        return False

    # A certified layer must account for every angular candidate already
    # recorded elsewhere, including known-infeasible maps and any discovery.
    if old_status == "certified" and not (new_new <= old_new and new_bad <= old_bad and new_seen <= old_seen):
        raise ValueError(f"New evidence contradicts the existing certificate for layer {layer}")
    if new_status == "certified":
        if not (old_new <= new_new and old_bad <= new_bad and old_seen <= new_seen):
            raise ValueError(f"The incoming certificate loses existing evidence for layer {layer}")
        return old_status != "certified"
    if old_status == "certified":
        return False

    # Do not discard even an uncertain candidate from an open search. When
    # the two snapshots independently retain different candidates, they must
    # be reconciled by a new search, not by choosing the larger raw count.
    old_into_new = old_new <= new_new and old_bad <= new_bad and old_seen <= new_seen
    new_into_old = new_new <= old_new and new_bad <= old_bad and new_seen <= old_seen
    if not old_into_new and not new_into_old:
        raise ValueError(f"Incomparable open-map evidence for layer {layer}")
    if old_into_new != new_into_old:
        return old_into_new
    def progress(cert):
        audit = cert["detail"]["angular_audit"]
        return (not audit["unresolved_boundaries"], audit["search"]["nodes"])
    return progress(new) > progress(old)


def merge_sources(db, paths, signature):
    """Import results from directories or read-only SQLite snapshots. Return changed layer count.

    The target plan and source plan must have identical signatures. The target's
    actual plan row is used for every imported certificate. All sources in one
    call merge atomically, also when called inside an existing transaction.
    """
    meta = dict(db.execute("SELECT key,value FROM meta"))
    if meta.get("signature") != signature or not meta.get("plan_sha256"):
        raise ValueError("The destination is missing its current sweep/plan signature")
    main_path = next(path for _, name, path in db.execute("PRAGMA database_list") if name == "main")
    selected = "SELECT id,status,cert,sha,has_new FROM results"
    changes = set()
    db.execute("SAVEPOINT merge_sweep_sources")
    try:
        # Reserve the destination writer before checking for an existing result.
        db.execute("UPDATE meta SET value=value WHERE 0")
        for source_path in paths:
            path = Path(source_path)
            if path.is_dir():
                path = path/"sweep.sqlite"
            if not path.is_file() or (main_path and path.samefile(main_path)):
                raise ValueError(f"Expected a separate source sweep database at {path}")
            with closing(sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)) as src:
                src.execute("BEGIN")
                source_meta = dict(src.execute("SELECT key,value FROM meta"))
                if (source_meta.get("signature"), source_meta.get("plan_sha256")) != (signature, meta["plan_sha256"]):
                    raise ValueError(f"Incompatible sweep or plan signature in {path}")
                for row in src.execute(selected+" ORDER BY id"):
                    try:
                        incoming = _stored(db, row)
                        existing = db.execute(selected+" WHERE id=?", (row[0],)).fetchone()
                        if existing is not None:
                            old = _stored(db, existing)
                            if existing[3] == row[3] or not _prefer(old, incoming):
                                continue
                        store_cert(db, incoming)
                        changes.add(row[0])
                    except (ValueError, KeyError, TypeError) as exc:
                        raise ValueError(f"Cannot merge {path}, layer {row[0]}: {exc}") from exc
    except BaseException:
        db.execute("ROLLBACK TO merge_sweep_sources")
        db.execute("RELEASE merge_sweep_sources")
        raise
    db.execute("RELEASE merge_sweep_sources")
    return len(changes)
