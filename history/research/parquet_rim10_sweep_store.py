"""Transactional catalogue, compact certificates, and unmarked sweep summaries."""
import hashlib
import json
import os
import tempfile
from collections import Counter
from functools import cache
from pathlib import Path

from parquet_rim10_search import digest
from parquet_rim10_search_topology import map_code
from parquet_rim10_sweep_plan import LAYER_COUNT, RIM_COUNT, UNMARKED_BASELINE, plan_rows


STATES = ("needs_detail", "certified", "open", "audit_error")
PLAN_COLUMNS = "id,rim,idx,strips,bridges,counts,rank"


def canonical(obj):
    return json.dumps(obj,sort_keys=True,separators=(",", ":"),allow_nan=False)


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile("w",dir=path.parent,delete=False,encoding="utf-8") as tmp:
        name = tmp.name
        try:
            json.dump(obj,tmp,indent=2,allow_nan=False)
            tmp.write("\n")
            tmp.flush()
            os.fsync(tmp.fileno())
        except BaseException:
            Path(name).unlink(missing_ok=True)
            raise
    try:
        os.replace(name,path)
    finally:
        Path(name).unlink(missing_ok=True)


def rim_name(rim):
    return rim if isinstance(rim,str) else "-".join(map(str,rim))


def _plan_hash(rows):
    h = hashlib.sha256()
    for row in rows:
        h.update(canonical(tuple(row)).encode() + b"\n")
    return h.hexdigest()


def initialize(db, signature):
    """Create the full plan once. Validate the frozen plan and signature on resume."""
    db.execute("PRAGMA foreign_keys=ON")
    db.executescript("""
        CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY,value TEXT NOT NULL);
        CREATE TABLE IF NOT EXISTS plan(
            id INTEGER PRIMARY KEY, rim TEXT NOT NULL, idx INTEGER NOT NULL,
            strips TEXT NOT NULL, bridges TEXT NOT NULL, counts TEXT NOT NULL, rank INTEGER NOT NULL,
            UNIQUE(rim,idx));
        CREATE TABLE IF NOT EXISTS results(
            id INTEGER PRIMARY KEY REFERENCES plan(id),status TEXT NOT NULL,
            cert TEXT NOT NULL,sha TEXT NOT NULL,has_new INTEGER NOT NULL CHECK(has_new IN (0,1)));
        CREATE INDEX IF NOT EXISTS sweep_plan_by_rank ON plan(rank,idx);
        CREATE INDEX IF NOT EXISTS sweep_discoveries ON results(id) WHERE has_new=1;
    """)
    with db:
        db.execute("BEGIN IMMEDIATE")
        meta = dict(db.execute("SELECT key,value FROM meta"))
        if meta:
            if meta.get("signature") != signature:
                raise ValueError("The checkpoint belongs to a different sweep build or input data.")
            total, = db.execute("SELECT COUNT(*) FROM plan").fetchone()
            actual_hash = _plan_hash(db.execute(f"SELECT {PLAN_COLUMNS} FROM plan ORDER BY id"))
            if total != LAYER_COUNT or meta.get("plan_sha256") != actual_hash:
                raise ValueError("The saved plan does not match its recorded fingerprint.")
            return
        if any(db.execute(f"SELECT 1 FROM {table} LIMIT 1").fetchone() for table in ("plan","results")):
            raise ValueError("The checkpoint contains sweep rows without a signed plan.")
        rows = list(plan_rows())
        weights = Counter()
        for _,rim,_,_,counts in rows:
            weights[rim] += counts["oriented"]
        rank = {rim:i for i,rim in enumerate(sorted(weights,key=lambda k:(-weights[k],k)))}
        records = [(i,rim_name(rim),index,canonical(key[0]),canonical(key[1]),canonical(counts),rank[rim])
                   for i,rim,index,key,counts in rows]
        db.executemany("INSERT INTO plan VALUES (?,?,?,?,?,?,?)",records)
        db.executemany("INSERT INTO meta VALUES (?,?)",
                       (("signature",signature),("plan_sha256",_plan_hash(records))))


def _type_code(item):
    faces = [(f["vertices"],f["corner_labels"]) for f in item["facets"]]
    code = map_code(faces,seed=None)
    if (item.get("outside_known_families_certified") is not True
            or item["realization"]["status"] != "realized" or item["unmarked_map_sha256"] != digest(code)):
        raise ValueError("A reported new PP type lacks a matching realized unmarked map.")
    return code


def _read_audit(audit):
    search = audit["search"]
    leaves = search.get("closed_leaves",0)
    if type(leaves) is not int or leaves < 0 or type(search["nodes"]) is not int or search["nodes"] < leaves:
        raise ValueError("Invalid count of terminal leaves or visited nodes")
    unresolved = audit["unresolved_boundaries"]
    if not isinstance(unresolved,list) or not isinstance(audit["rejections"],dict):
        raise ValueError("Malformed angular audit")
    return leaves, unresolved


@cache
def classical_signature():
    from parquet_rim10_exhaust import input_signature
    return input_signature()


def _validate_classical(cert):
    """An exhausted set of distinct marked maps is an upper bound directly."""
    audit = cert["classical_audit"]
    row = audit["layer"]
    target = cert["family"]["marked"]
    if (cert["status"] != "certified" or any(k in cert for k in ("count_audit","detail","detail_error"))
            or audit["source_inputs_sha256"] != classical_signature()
            or row["index"] != cert["index"] or canonical(row["strip_assignments"]) != canonical(cert["strip_assignments"])
            or canonical(row["bridge_words"]) != canonical(cert["bridge_words"])
            or row["angular_exhausted"] is not True or row["unresolved_boundaries"] != []
            or row["comparison"] not in ("exhausted angular set equals realized family lower bound",
                                         "individual known-family comparison")
            or type(row["nodes"]) is not int or row["nodes"] < target
            or any(type(n) is not int or n != target for n in
                   (row["known_family_marked_types"], row["angular_marked_maps"],
                    audit["distinct_marked_maps"], audit["known_marked_maps"]))):
        raise ValueError(f"Layer {cert['layer_id']}: inconsistent classical marked-map proof")
    for k in ("report_sha256","marked_map_set_sha256"):
        s = audit[k]
        if not isinstance(s,str) or len(s)!=64 or any(c not in "0123456789abcdef" for c in s):
            raise ValueError(f"Layer {cert['layer_id']}: invalid classical evidence digest")


def validate_cert(db, cert):
    """Check mathematical and plan-field consistency; raises on an invalid certificate."""
    i = cert["layer_id"]
    plan = db.execute("""SELECT rim,idx,strips,bridges,counts,value FROM plan JOIN meta
                         ON meta.key='signature' WHERE id=?""",(i,)).fetchone()
    if not plan or (rim_name(cert["rim"]),cert["index"],canonical(cert["strip_assignments"]),
                    canonical(cert["bridge_words"]),canonical(cert["family"]),cert["input_sha256"]) != tuple(plan):
        raise ValueError(f"Layer {i}: certificate identity differs from its plan entry")
    status, method = cert["status"],cert["method"]
    if method == "classical_marked":
        _validate_classical(cert)
        return
    if status not in STATES or method not in ("count","detail"):
        raise ValueError(f"Layer {i}: unknown certificate status or method")
    family = cert["family"]
    leaves, holes = _read_audit(cert["count_audit"])
    passed = not holes and leaves == family["oriented"]
    reason = "unresolved" if holes else ("excess" if leaves > family["oriented"]
                                         else ("deficit" if leaves < family["oriented"] else None))
    if cert["exception_reason"] != reason:
        raise ValueError(f"Layer {i}: exception reason differs from the count audit")
    if status == "audit_error":
        if method != "detail" or not cert.get("detail_error"):
            raise ValueError(f"Layer {i}: audit error lacks its diagnostic")
        return
    if status == "needs_detail":
        if passed or method != "count" or cert.get("detail") is not None:
            raise ValueError(f"Layer {i}: invalid exception awaiting detailed search")
        return
    if method == "count":
        if status != "certified" or not passed or cert.get("detail") is not None:
            raise ValueError(f"Layer {i}: raw count cannot establish the claimed result")
        return
    if passed or reason == "deficit" or cert.get("count_error"):
        raise ValueError(f"Layer {i}: the fast audit does not support this detailed result")
    detail = cert["detail"]
    if (detail["inputs_sha256"] != cert["input_sha256"] or rim_name(detail["rim"]) != plan[0]
            or detail["index"] != cert["index"] or canonical(detail["strip_assignments"]) != plan[2]
            or canonical(detail["bridge_words"]) != plan[3] or detail["known_family_marked_types"] != family["marked"]):
        raise ValueError(f"Layer {i}: detailed report belongs to a different starting layer")
    detailed_leaves, detailed_holes = _read_audit(detail["angular_audit"])
    if detailed_leaves != leaves or bool(detailed_holes) != bool(holes):
        raise ValueError(f"Layer {i}: fast and detailed angular traversals disagree")
    known, marked = detail["known_marked_types_found"], detail["angular_marked_maps"]
    if (not 0 <= known <= min(family["marked"],marked) or marked > detailed_leaves
            or (not detailed_holes and (known != family["marked"] or detailed_leaves < family["oriented"]))):
        raise ValueError(f"Layer {i}: inconsistent detailed angular or known-family count")
    outside_maps = sum(len(detail[field]) for field in (
        "new_pp_types","unverified_candidates","metrically_excluded_maps"))
    if (not 0 <= detail["known_unmarked_types_found"] <= known or outside_maps > marked-known
            or bool(outside_maps) != bool(marked-known)):
        raise ValueError(f"Layer {i}: marked candidates disagree with the unmarked map evidence")
    exhausted = not detailed_holes and not detail["unverified_candidates"]
    if detail["exhausted"] is not exhausted or exhausted != (status == "certified"):
        raise ValueError(f"Layer {i}: unresolved detailed geometry or boundary disagrees with its status")
    for item in detail["new_pp_types"]:
        _type_code(item)


def store_cert(db, cert):
    """Validate and upsert one certificate within the caller's transaction."""
    validate_cert(db,cert)
    raw = canonical(cert)
    sha = hashlib.sha256(raw.encode()).hexdigest()
    has_new = bool((cert.get("detail") or {}).get("new_pp_types"))
    db.execute("""INSERT INTO results(id,status,cert,sha,has_new) VALUES (?,?,?,?,?)
                  ON CONFLICT(id) DO UPDATE SET status=excluded.status,cert=excluded.cert,
                  sha=excluded.sha,has_new=excluded.has_new""",
               (cert["layer_id"],cert["status"],raw,sha,int(has_new)))


def _decode(row):
    i,status,raw,sha,has_new = row
    if hashlib.sha256(raw.encode()).hexdigest() != sha:
        raise ValueError(f"Layer {i}: stored certificate fingerprint mismatch")
    cert = json.loads(raw)
    if (cert["layer_id"] != i or cert["status"] != status
            or bool((cert.get("detail") or {}).get("new_pp_types")) != bool(has_new)):
        raise ValueError(f"Layer {i}: certificate index fields disagree")
    return cert


def _discoveries(db, names):
    """Use the exact unmarked dart code; the hash is only a published identifier."""
    union = {}
    for rim,*columns in db.execute("""SELECT p.rim,r.id,r.status,r.cert,r.sha,r.has_new
                                     FROM results r JOIN plan p ON p.id=r.id WHERE r.has_new=1
                                     AND r.status IN ('open','certified') ORDER BY r.id"""):
        if names is not None and rim not in names:
            continue
        cert = _decode(columns)
        for item in cert["detail"]["new_pp_types"]:
            code = _type_code(item)
            entry = union.setdefault(code,dict(item,layer_ids=[]))
            if not entry["layer_ids"] or cert["layer_id"] != entry["layer_ids"][-1]:
                entry["layer_ids"].append(cert["layer_id"])
    return [union[key] for key in sorted(union)]


def summary(db, rim_names=None):
    """Report selection totals and an exact global count only on complete global coverage."""
    names = None if rim_names is None else {rim_name(r) for r in rim_names}
    inventory = {}
    for rim,status,amount in db.execute("""SELECT p.rim,COALESCE(r.status,'pending'),COUNT(*)
                 FROM plan p LEFT JOIN results r ON p.id=r.id GROUP BY p.rim,r.status"""):
        inventory.setdefault(rim,Counter())[status] = amount
    if names is None:
        names = set(inventory)
    elif not names <= inventory.keys():
        raise ValueError(f"Unknown rims in sweep selection: {sorted(names - inventory.keys())}")
    totals = Counter({s:0 for s in ("pending",*STATES)})
    started = processed = certified = 0
    for rim in names:
        status = inventory[rim]
        totals.update(status)
        started += sum(status.values()) > status["pending"]
        processed += status["pending"] + status["needs_detail"] == 0
        certified += sum(status.values()) == status["certified"]
    discovered = _discoveries(db,names)
    done = len(inventory) == RIM_COUNT and sum(s["certified"] for s in inventory.values()) == LAYER_COUNT
    selection_done = bool(names) and certified == len(names)
    exact = None
    if done or selection_done:
        # A final statement, including one for a shard, rechecks the evidence
        # and the link to its planned input on every certified layer in scope.
        for rim,*row in db.execute("""SELECT p.rim,r.id,r.status,r.cert,r.sha,r.has_new
                                     FROM results r JOIN plan p ON p.id=r.id ORDER BY r.id"""):
            if done or rim in names:
                validate_cert(db,_decode(row))
    if done:
        global_new = discovered if len(names) == RIM_COUNT else _discoveries(db,None)
        exact = UNMARKED_BASELINE + len(global_new)
    methods = Counter(json.loads(raw)["method"] for rim,raw in db.execute(
        """SELECT p.rim,r.cert FROM results r JOIN plan p ON p.id=r.id WHERE r.status='certified'""")
                          if rim in names)
    return {"total_rims":len(names),"started_rims":started,"processed_rims":processed,"certified_rims":certified,
            "total_layers":sum(totals.values()),"started_layers":sum(totals.values())-totals["pending"],
            "processed_layers":totals["certified"]+totals["open"]+totals["audit_error"],
            "certified_layers":totals["certified"],"count_certified_layers":methods["count"],
            "detail_certified_layers":methods["detail"],"classical_marked_certified_layers":methods["classical_marked"],
            "status_counts":dict(totals),
            "selection_complete":selection_done,"global_exhausted":done,
            "baseline_unmarked_types":UNMARKED_BASELINE,"new_pp_type_count":len(discovered),
            "new_pp_types":discovered,"exact_global_unmarked_types":exact}


def export_rim(db,rim,path):
    name = rim_name(rim)
    report = summary(db,[name])
    report["rim"] = [int(i) for i in name.split("-")]
    report["certificates"] = []
    for row in db.execute("""SELECT r.id,r.status,r.cert,r.sha,r.has_new FROM results r JOIN plan p
                             ON p.id=r.id WHERE p.rim=? ORDER BY p.idx""",(name,)):
        cert = _decode(row)
        validate_cert(db,cert)
        report["certificates"].append({**cert,"certificate_sha256":row[3]})
    write_json(path,report)
    return report
