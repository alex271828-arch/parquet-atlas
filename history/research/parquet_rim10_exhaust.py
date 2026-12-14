"""Search one n=10 rim of the residual (3,6,6,6,6) classification.

Run from the project with python3.10 research/parquet_rim10_exhaust.py --rim A M C.
Read report.json in the output directory. new_pp_types contains incidence,
corner labels and exact coordinates for each certified discovery up to symmetry.
Unverified angular maps and unresolved branches are included separately.
Exit status 0 certifies the selected layers. Check whole_rim_exhausted for a
whole-rim result. Exit status 2 includes unfinished searches and input errors.
Rerun with the same output directory to resume at a first-layer boundary.
"""
import argparse
import ast
import fcntl
import hashlib
import json
import sqlite3
import sys
import tempfile
import zlib
from pathlib import Path

from flint import ctx

from parquet_rim10_family_models import known_counts
from parquet_rim10_search import digest, search
from parquet_rim10_search_topology import map_code

ROOT = Path(__file__).resolve().parents[1]
BASELINE = "All previously counted n=10 dodecahedral families, including diminished and both gyrated cupolas"


def packed(code):
    # Store the entire canonical dart table on disk. Hashes are display identifiers.
    return zlib.compress(json.dumps(code, separators=(",", ":")).encode("ascii"), level=1)


def input_signature():
    h = hashlib.sha256()
    pending, sources = [Path(__file__).resolve()], set()
    while pending:
        path = pending.pop()
        if path in sources:
            continue
        sources.add(path)
        for node in ast.walk(ast.parse(path.read_bytes())):
            if isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            elif isinstance(node, ast.Import):
                names = [alias.name for alias in node.names]
            else:
                continue
            pending.extend(p for name in names if (p := path.with_name(name.split(".")[0]+".py")).is_file())
    for path in sorted(sources) + [ROOT/"output"/name for name in
                           ("parquet-rim10-arc-table.json", "parquet-rim10-families.json")]:
        h.update(path.name.encode() + b"\0")
        h.update(path.read_bytes())
    return h.hexdigest()


def initialize(db, settings):
    db.executescript("""
        CREATE TABLE IF NOT EXISTS settings (id INTEGER PRIMARY KEY, value TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS types (
            id INTEGER PRIMARY KEY, code BLOB NOT NULL UNIQUE,
            known INTEGER NOT NULL DEFAULT 0, outside INTEGER NOT NULL DEFAULT 0,
            realized INTEGER NOT NULL DEFAULT 0, infeasible INTEGER NOT NULL DEFAULT 0, example TEXT,
            CHECK (NOT (known AND outside)), CHECK (NOT (infeasible AND (realized OR known))));
        CREATE TABLE IF NOT EXISTS marks (
            layer INTEGER NOT NULL, code BLOB NOT NULL, type INTEGER NOT NULL REFERENCES types,
            PRIMARY KEY (layer,code)) WITHOUT ROWID;
        CREATE TABLE IF NOT EXISTS layers (id INTEGER PRIMARY KEY, result TEXT NOT NULL);
    """)
    config = json.dumps(settings, sort_keys=True)
    with db:
        db.execute("INSERT OR IGNORE INTO settings VALUES(1,?)", (config,))
        if db.execute("SELECT value FROM settings WHERE id=1").fetchone()[0] != config:
            raise ValueError("This checkpoint belongs to different inputs or search settings. Choose another output directory.")


def record_map(db, layer, facets):
    faces = [(f.ring, f.word) for f in facets]
    marked = packed(map_code(faces))
    if db.execute("SELECT 1 FROM marks WHERE layer=? AND code=?", (layer,marked)).fetchone():
        return
    code = packed(map_code(faces, seed=None))
    db.execute("INSERT OR IGNORE INTO types(code) VALUES(?)", (code,))
    db.execute("INSERT INTO marks SELECT ?,?,id FROM types WHERE code=?", (layer,marked,code))


def examine_map(db, layer, facets):
    from parquet_rim10_known_maps import known_family
    from parquet_rim10_realization import certify_realization

    faces = [(f.ring, f.word) for f in facets]
    row = db.execute("""SELECT t.id,t.known,t.outside,t.realized,t.infeasible,t.example FROM types t
                        JOIN marks m ON t.id=m.type WHERE m.layer=? AND m.code=?""",
                     (layer,packed(map_code(faces)))).fetchone()
    if row is None:
        raise RuntimeError("The second traversal reached a marked map missing from the first traversal.")
    type_id, known, outside, realized, infeasible, example = row
    if known or realized or infeasible:
        return
    if example is None and not outside and known_family(faces) is not None:
        db.execute("UPDATE types SET known=1 WHERE id=?", (type_id,))
        return
    # The same incidence type can occur with another framing. Retry a failed
    # geometric witness even when the angular map has already been seen.
    certificate = certify_realization(facets)
    if certificate["status"] == "unverified" and example is not None:
        return
    representative = {"unmarked_map_sha256":digest(map_code(faces,seed=None)),
                      "marked_facet":0, "first_layer_index":layer,
                      "facets":[{"vertices":ring, "corner_labels":word} for ring,word in faces],
                      "realization":certificate}
    # The inverse reconstructs and compares the full angular map in each
    # of the four prior families. The independent orbit count audits it.
    db.execute("UPDATE types SET outside=1,realized=?,infeasible=?,example=? WHERE id=?",
               (certificate["status"]=="realized",certificate["status"]=="infeasible",
                json.dumps(representative), type_id))


def layer_search(db, index, key, disk, issue, expected, node_limit, check_maps):
    strips, bridges = key
    row = {"index":index, "strip_assignments":strips, "bridge_words":bridges,
           "known_family_marked_types":expected, "node_limit":node_limit}
    if issue is not None:
        return dict(row, nodes=0, angular_marked_maps=0, angular_exhausted=False,
                    unresolved_boundaries=[{"reason":issue}])
    _, audit = search(disk, node_limit=node_limit, on_closed=lambda fs: record_map(db,index,fs))
    unfinished = audit["unresolved_boundaries"]
    count, = db.execute("SELECT count(*) FROM marks WHERE layer=?", (index,)).fetchone()
    if not unfinished and count < expected:
        raise RuntimeError(f"Layer {index} missed known marked maps: found {count}, expected at least {expected}")
    ids = "SELECT type FROM marks WHERE layer=?"
    if not unfinished and count == expected and not check_maps:
        # A complete angular superset and its realized subset have equal size.
        db.execute("UPDATE types SET known=1,example=NULL,realized=0 WHERE id IN (" + ids + ")", (index,))
        method = "exhausted angular set equals realized family lower bound"
    else:
        if db.execute("SELECT 1 FROM types WHERE NOT known AND id IN ("+ids+") LIMIT 1", (index,)).fetchone():
            _, replay = search(disk, node_limit=node_limit, on_closed=lambda fs: examine_map(db,index,fs))
            if replay != audit:
                raise RuntimeError(f"The two angular traversals disagree in layer {index}")
        recognized, = db.execute("""SELECT count(*) FROM marks m JOIN types t ON t.id=m.type
                                    WHERE m.layer=? AND t.known""", (index,)).fetchone()
        if recognized > expected or (not unfinished and recognized != expected):
            raise RuntimeError(f"Layer {index} recognized {recognized} of {expected} known marked types; check the family comparison.")
        if recognized == expected:
            # All marked members of the baseline are accounted for on this
            # layer. Anything else on it is outside that baseline, even if
            # the angular traversal still has an open branch.
            db.execute("UPDATE types SET outside=1 WHERE NOT known AND id IN ("+ids+")", (index,))
        method = "individual known-family comparison"
    return dict(row, nodes=audit["search"]["nodes"], angular_marked_maps=count,
                angular_exhausted=not unfinished, unresolved_boundaries=unfinished, comparison=method)


def previous_types(paths):
    result = {}
    for path in paths:
        previous = json.loads(path.read_text())
        for item in previous["new_pp_types"] + previous.get("previously_reported_pp_types", []):
            faces = [(f["vertices"],f["corner_labels"]) for f in item["facets"]]
            code = map_code(faces, seed=None)
            if (item["realization"]["status"] != "realized" or not item["outside_known_families_certified"]
                    or digest(code) != item["unmarked_map_sha256"]):
                raise ValueError(f"Invalid previously reported type in {path}")
            result.setdefault(packed(code), []).append(str(path))
    return result


def write_report(db, path, rim, strip_filter, total_layers, requested, previous=None, previous_reports=()):
    layers = [json.loads(row[0]) for row in db.execute("SELECT result FROM layers ORDER BY id")]
    verified, pending, excluded, seen = [], [], [], []
    for code,outside,realized,infeasible,raw in db.execute(
            "SELECT code,outside,realized,infeasible,example FROM types WHERE NOT known ORDER BY code"):
        item = json.loads(raw)
        item["outside_known_families_certified"] = bool(outside)
        if infeasible:
            excluded.append(item)
        elif previous and code in previous and outside and realized:
            item["previous_reports"] = previous[code]
            seen.append(item)
        elif outside and realized:
            verified.append(item)
        else:
            pending.append(item)
    known, = db.execute("SELECT count(*) FROM types WHERE known").fetchone()
    angular_done = len(layers)==requested and all(r["angular_exhausted"] for r in layers)
    complete = angular_done and not pending
    report = {"rim":rim, "strip_filter":strip_filter, "novelty_baseline":BASELINE,
              "previous_reports_compared":[str(p) for p in previous_reports],
              "first_layers_on_rim":total_layers, "first_layers_selected":requested,
              "first_layers_visited":len(layers), "angular_search_exhausted_for_selection":angular_done,
              "selected_pp_classification_complete":complete, "whole_rim_exhausted":complete and requested==total_layers,
              "known_unmarked_types_found":known, "certified_unmarked_pp_types_found":known+len(verified)+len(seen),
              "new_pp_type_count":len(verified),
              "new_pp_types":verified, "previously_reported_pp_types":seen,
              "unverified_candidates":pending, "metrically_excluded_maps":excluded, "layers":layers}
    with tempfile.NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as tmp:
        json.dump(report,tmp,indent=2, allow_nan=False)
        tmp.write("\n")
    Path(tmp.name).replace(path)
    return report


def run(rim, output, strip_filter=None, node_limit=None, check_maps=False, previous_reports=()):
    from parquet_rim10_search_disks import rim_case_outcomes

    if node_limit is not None and node_limit < 1:
        raise ValueError("The node limit must be positive.")
    expected = known_counts(rim)
    keys = sorted(expected)
    indexed = {key:i for i,key in enumerate(keys,1) if strip_filter is None or key[0]==strip_filter}
    if not indexed:
        raise ValueError(f"Strip triple {strip_filter} does not occur on rim {rim}.")
    path = output/"report.json"
    if any(p.resolve() == path.resolve() for p in previous_reports):
        raise ValueError("Use reports from other searches for --previous.")
    previous = previous_types(previous_reports)
    output.mkdir(parents=True, exist_ok=True)
    lock = (output/".search.lock").open("a")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        lock.close()
        raise ValueError(f"Another search is writing to {output}.") from None
    db = sqlite3.connect(output/"search.sqlite")
    try:
        initialize(db, {"rim":rim, "strip_filter":strip_filter, "check_maps":check_maps,
                        "inputs_sha256":input_signature(), "zlib":zlib.ZLIB_RUNTIME_VERSION})
        def publish():
            return write_report(db,path,rim,strip_filter,len(keys),len(indexed),previous,previous_reports)
        report = publish()
        visited = set()
        with ctx.workprec(192):
            for key, disk, issue in rim_case_outcomes(rim):
                if key not in expected or key in visited:
                    raise RuntimeError(f"Unexpected or duplicate first layer {key}")
                visited.add(key)
                if key not in indexed:
                    continue
                i = indexed[key]
                existing = db.execute("SELECT result FROM layers WHERE id=?", (i,)).fetchone()
                if existing:
                    prior = json.loads(existing[0])
                    limit = prior["node_limit"]
                    if prior["angular_exhausted"] or limit is None or (node_limit is not None and limit >= node_limit):
                        continue
                print(f"Rim {rim}, first layer {i}/{len(keys)}, strips {key[0]}", file=sys.stderr, flush=True)
                with db:
                    db.execute("BEGIN IMMEDIATE")
                    row = layer_search(db,i,key,disk,issue,expected[key],node_limit,check_maps)
                    db.execute("INSERT OR REPLACE INTO layers VALUES(?,?)", (i,json.dumps(row)))
                report = publish()
        if visited != set(expected):
            raise RuntimeError("The angular first-layer list differs from the independent family layer list.")
        return report
    finally:
        db.close()
        lock.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rim", required=True, nargs=3, type=int, metavar=("A","M","C"),
                        help="canonical oriented arc IDs from the n=10 table")
    parser.add_argument("--output", type=Path, help="directory for report and checkpoints")
    parser.add_argument("--strips", nargs=3, type=int, help="optional first-layer strip triple")
    parser.add_argument("--node-limit", type=int, help="optional exploration limit per first layer")
    parser.add_argument("--check-maps", action="store_true", help="compare individual maps even on exact-count layers")
    parser.add_argument("--previous", action="append", type=Path, default=[], metavar="REPORT",
                        help="also compare against discoveries in a previous report (repeatable)")
    args = parser.parse_args()
    rim = tuple(args.rim)
    folder = "rim10-" + "-".join(map(str,rim))
    if args.strips:
        folder += "-strips-" + "-".join(map(str,args.strips))
    if args.check_maps:
        folder += "-checked"
    out = args.output or (ROOT/"output"/folder)
    try:
        result = run(rim,out,tuple(args.strips) if args.strips else None,args.node_limit,args.check_maps,args.previous)
    except ValueError as exc:
        parser.exit(2,f"{exc}\n")
    except KeyboardInterrupt:
        parser.exit(130,"Interrupted. Completed first layers are saved. Rerun the same command to resume.\n")
    print(f"Report: {out/'report.json'}\nKnown unmarked types: {result['known_unmarked_types_found']}"
          f"\nNew PP types: {result['new_pp_type_count']}\nUnverified candidates: {len(result['unverified_candidates'])}"
          f"\nWhole rim exhausted: {result['whole_rim_exhausted']}")
    return 0 if result["selected_pp_classification_complete"] else 2


if __name__ == "__main__":
    sys.exit(main())
