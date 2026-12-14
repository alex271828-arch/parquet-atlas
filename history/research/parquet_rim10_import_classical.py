"""Credit saved classical angular traversals in a frozen count-first checkpoint.

Usage: python3.10 research/parquet_rim10_import_classical.py --output DIR FILE ...
The input reports must contain the raw leaf audit and full marked map list for
each included strip-and-bridge assignment. A partial-rim report credits only
the individually checked layers it contains.
"""
import argparse
from contextlib import closing
import hashlib
import json
from pathlib import Path
import re
import sqlite3

from parquet_rim10_sweep import count_result, rim_name, signature, writer_lock
from parquet_rim10_sweep_merge import _prefer, _stored
from parquet_rim10_sweep_store import canonical, initialize, store_cert, validate_cert

SHA = re.compile(r"[0-9a-f]{64}")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checked_audit(row):
    audit = {k:row[k] for k in ("search","rejections","unresolved_boundaries")}
    search = audit["search"]
    require(audit["unresolved_boundaries"] == [], "The raw search has open branches")
    counts = [search["closed_leaves"], search.get("forced_steps",0), search.get("branching_steps",0),
              *audit["rejections"].values()]
    require(all(type(x) is int and x>=0 for x in counts) and sum(counts)==search["nodes"],
            "Node accounting in the raw search is inconsistent")
    return audit


def read_certificates(db, path, stamp):
    raw = Path(path).read_bytes()
    report = json.loads(raw)
    file_sha = hashlib.sha256(raw).hexdigest()
    rim = report["rim"]
    require(report["exhaustive_realized_result_for_selected_layers"] is True
            and report["unresolved_boundaries"] == 0, "Report does not certify its selected layers")
    rows = report["assignments"]
    require(len(rows)==report["first_layers"] and bool(rows), "Incorrect number of first layers")
    plan = {(s,b):(i,j,json.loads(c)) for i,j,s,b,c in db.execute(
        "SELECT id,idx,strips,bridges,counts FROM plan WHERE rim=?",(rim_name(rim),))}
    require(plan and (report["scope"] != "all first layers" or len(plan)==len(rows)),
            "Rim or complete first-layer inventory differs from plan")
    if "total_first_layers_on_rim" in report:
        require(report["total_first_layers_on_rim"]==len(plan),"Rim size differs from plan")
    seen, marked, certs = set(), {}, []
    for row in rows:
        key = canonical(row["strip_assignments"]),canonical(row["bridge_words"])
        require(key in plan and key not in seen, "Unknown or duplicated strip-and-bridge assignment")
        seen.add(key)
        layer, index, family = plan[key]
        audit = checked_audit(row)
        maps = row["closed_marked_to_unmarked"]
        require(isinstance(maps,dict) and all(SHA.fullmatch(k) and SHA.fullmatch(v) for k,v in maps.items())
                and row["marked_maps"] == len(maps) == family["marked"]
                and row["unmarked_maps"] == len(set(maps.values())),
                f"Layer {layer} disagrees with its independent marked count or unmarked hashes")
        require(not row.get("additional_angular_candidates") and not row.get("missing_controls"),
                f"Layer {layer} has an inconsistent control comparison")
        if "reverse_edge_order" in row:
            rev = row["reverse_edge_order"]
            checked_audit(rev)
            require(rev["same_closed_maps"] is True, f"Layer {layer} did not reproduce its maps in reverse order")
        for k,v in maps.items():
            require(marked.setdefault(k,v) == v, f"Inconsistent unmarked map for {k}")
        provenance = {"format":"classical angular traversal with complete marked map fingerprints",
                      "report":Path(path).name, "report_sha256":file_sha,
                      "assignment_sha256":hashlib.sha256(canonical(row).encode()).hexdigest(),
                      "marked_maps":len(maps), "unmarked_maps":row["unmarked_maps"]}
        cert = count_result({"input_sha256":stamp, "layer_id":layer, "rim":rim, "index":index,
                             "strip_assignments":row["strip_assignments"], "bridge_words":row["bridge_words"],
                             "family":family, "classical_source":provenance}, audit)
        require(cert["status"]=="certified", f"Layer {layer} does not meet its oriented family bound")
        validate_cert(db,cert)
        certs.append(cert)
    require(report["marked_maps"]==len(marked) and report["unmarked_maps"]==len(set(marked.values()))
            and report["nodes"]==sum(c["count_audit"]["search"]["nodes"] for c in certs),
            "Incorrect aggregate map or node counts")
    if "closed_leaves" in report:
        require(report["closed_leaves"]==sum(c["count_audit"]["search"]["closed_leaves"] for c in certs),
                "Incorrect aggregate leaf count")
    return certs


def import_reports(db, paths, stamp):
    """Import all documents in one transaction. Return (checked, added or upgraded)."""
    checked = changed = 0
    with db:
        db.execute("BEGIN IMMEDIATE")
        for path in paths:
            for cert in read_certificates(db,path,stamp):
                checked += 1
                row = db.execute("SELECT id,status,cert,sha,has_new FROM results WHERE id=?",
                                 (cert["layer_id"],)).fetchone()
                if row is not None and not _prefer(_stored(db,row),cert):
                    continue
                store_cert(db,cert)
                changed += 1
    return checked,changed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("reports",nargs="+",type=Path)
    args = parser.parse_args()
    stamp = signature()
    with writer_lock(args.output), closing(sqlite3.connect(args.output/"sweep.sqlite")) as db:
        initialize(db,stamp)
        checked,changed = import_reports(db,args.reports,stamp)
    print(f"Validated {checked} historical layer records; credited {changed} layers.")


if __name__ == "__main__":
    main()
