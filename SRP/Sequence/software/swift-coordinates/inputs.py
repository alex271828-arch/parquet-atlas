"""Read Universal Swift decisions and its positive-only realizations.json export.

Raw decisions omit the face list. Bind them to the original input bytes and
the candidate digest. A published export can supply Atlas IDs and tie order
only after all original realization fields agree by candidate and local ID.
"""

import csv
import json
import math
import re
from hashlib import sha256
from pathlib import Path


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _index(records, key):
    out = {}
    for item in records:
        value = item[key]
        _require(value not in out, f"Duplicate {key} {value!r}")
        out[value] = item
    return out


def _geometry(data):
    """Apply the same identity and label conventions as universal-swift/main.py."""
    faces = data if isinstance(data, list) else data["faces"]
    _require(isinstance(faces, list) and faces, "Missing face cycles")
    for face in faces:
        _require(
            isinstance(face, list)
            and len(face) >= 3
            and all(type(x) in (int, str) for x in face)
            and len(set(face)) == len(face),
            "Invalid face cycle",
        )
    cid = sha256(repr((-1, tuple(map(tuple, faces)))).encode()).hexdigest()
    if isinstance(data, dict):
        _require(data.get("candidate_id", cid) == cid, "Face list disagrees with candidate_id")
    labels = sorted(set().union(*faces), key=lambda v: (isinstance(v, str), v))
    indices = {v: i for i, v in enumerate(labels)}
    return cid, labels, [[indices[v] for v in f] for f in faces]


def _input_index(path):
    """Support JSON inputs and the original one-record-per-line Filter catalogues."""
    out = {}
    files = sorted(path.glob("*.json")) if path.is_dir() else [path]
    for f in files:
        raw = f.read_bytes()
        rows = raw.splitlines() if f.suffix == ".jsonl" else (raw,)
        for row in rows:
            obj = json.loads(row)
            cid, labels, faces = _geometry(obj)
            _require(cid not in out, f"Duplicate input candidate {cid}")
            out[cid] = (sha256(row).hexdigest(), labels, faces)
    _require(out, f"No input face lists in {path}")
    return out


def _permutation(values, n):
    return (
        isinstance(values, list)
        and all(type(v) is int for v in values)
        and sorted(values) == list(range(n))
    )


def _body(entry, n, exported):
    b = entry.copy()
    if exported:
        b["id"] = b.pop("swift_id")
        b["atlas_id"] = b.pop("identifier")
        _require(isinstance(b["atlas_id"], str) and b["atlas_id"].strip(), "Missing Atlas ID")
        _require(_permutation(b["to_atlas_labels"], n), "Invalid Atlas label permutation")
    else:
        _require(
            "atlas_id" not in b and "to_atlas_labels" not in b,
            "Unexpected Atlas metadata in raw Swift result",
        )
    _require(type(b["id"]) is int and b["id"] > 0, "Invalid local ID")
    _require(
        b["proper_embedding"] is True and b["kernel_nonempty"] is True, "Unverified realization"
    )
    _require(
        b["vertex_order"] == list(range(n)) and all(type(v) is int for v in b["vertex_order"]),
        "Swift vertex rows must use dense labels in order",
    )
    inside = b["interior_vertices"]
    _require(
        isinstance(inside, list)
        and all(type(i) is int and 0 <= i < n for i in inside)
        and len(set(inside)) == len(inside),
        "Invalid interior vertices",
    )
    boxed = "coordinate_boxes" in b
    _require(boxed != ("coordinates" in b), "Expected exactly one Swift coordinate representation")
    xyz = b["coordinate_boxes" if boxed else "coordinates"]
    _require(
        isinstance(xyz, list)
        and len(xyz) == n
        and all(isinstance(p, list) and len(p) == 3 for p in xyz),
        "Invalid coordinate dimensions",
    )
    if boxed:
        _require(
            isinstance(b["defining_equations"], str)
            and b["defining_equations"]
            and b["reflections"]
            and all(_permutation(p, n) for p in b["reflections"]),
            "Incomplete box definition",
        )
        _require(
            all(
                isinstance(t, list)
                and len(t) == 2
                and all(type(v) in (float, int) and math.isfinite(v) for v in t)
                and t[0] < t[1]
                for p in xyz
                for t in p
            ),
            "Invalid coordinate bounds",
        )
    else:
        _require(
            all(isinstance(t, str) and t.strip() for p in xyz for t in p),
            "Swift must provide exact coordinate strings",
        )
    return b


def _normalize(record, inputs, *, exported=False, k=None):
    cid = record["candidate_id"]
    name = cid if record["case"] is None else record["case"]
    digest = record["input_sha256"]
    _require(
        isinstance(name, str)
        and re.fullmatch(r"[A-Za-z0-9_.-]+", name)
        and name not in (".", ".."),
        "Invalid case name",
    )
    _require(
        isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest),
        f"{name} has invalid input SHA-256",
    )
    _require(
        type(record["unit_edge_length"]) in (float, int) and record["unit_edge_length"] == 1,
        f"{name} requires unit edges",
    )
    if exported:
        _require(
            record.get("status", "COMPLETE") == "COMPLETE"
            and record.get("global_search_complete", True) is True,
            f"{name} invalid positive export",
        )
        _, labels, faces = _geometry(record)
        status = "COMPLETE"
    else:
        _require(record["schema"] == "universal-swift-v1", f"{name} unsupported Swift schema")
        status = record["status"]
        _require(
            status in ("COMPLETE", "EMPTY") and record["global_search_complete"] is True,
            f"{name} {status}, no complete decision",
        )
        _require(inputs is not None, f"{name} needs its Swift input face list. Supply --inputs")
    if inputs is not None:
        _require(cid in inputs, f"{name} no input matching candidate_id {cid}")
        expected, labels, faces = inputs[cid]
        _require(digest == expected, f"{name} input SHA-256 mismatch")
    if not exported:
        _require(
            record["input_labels"] == labels
            and all(type(v) in (int, str) for v in record["input_labels"]),
            f"{name} input labels mismatch",
        )
    seeds = record.get("k", k) if exported else record["k"]
    _require(type(seeds) is int and 0 <= seeds <= 3, f"{name} invalid hinge count")
    entries = record["realizations"]
    count = record.get("proper_count", len(entries)) if exported else record["proper_count"]
    _require(
        isinstance(entries, list)
        and type(count) is int
        and len(entries) == count
        and (status == "COMPLETE") == bool(count),
        f"{name} inconsistent class count",
    )
    bodies = [_body(entry, len(labels), exported) for entry in entries]
    _require(
        sorted(b["id"] for b in bodies) == list(range(1, count + 1)),
        f"{name} duplicate or missing Swift realization ID",
    )
    # Keep the source order for tied counts. Local IDs are independent of position.
    bodies.sort(key=lambda b: len(b["interior_vertices"]))
    return {
        "case": name,
        "candidate_id": cid,
        "k": seeds,
        "unit_edge_length": 1,
        "input_sha256": digest,
        "status": status,
        "proper_count": count,
        "faces": faces,
        "input_labels": labels,
        "realizations": bodies,
    }


def _annotate(decision, exported):
    """Check the entire payload in Swift labels before taking the export order."""
    _require(
        all(decision[key] == exported[key] for key in decision if key != "realizations"),
        f"{decision['case']} export metadata mismatch",
    )
    raw = _index(decision["realizations"], "id")
    for item in exported["realizations"]:
        fields = {k: v for k, v in item.items() if k not in ("atlas_id", "to_atlas_labels")}
        _require(
            fields == raw[item["id"]], f"{decision['case']} export differs from Swift geometry"
        )
    return exported


def _check_atlas(maps, path):
    """Cross-check attached identifiers, vertex permutations and stable ties."""
    if not path.is_file() or not any("atlas_id" in b for m in maps for b in m["realizations"]):
        return
    with path.open(newline="") as stream:
        by_map = {}
        for row in csv.DictReader(stream):
            by_map.setdefault(row["candidate_id"], []).append(row)
    for m in maps:
        rows = by_map.get(m["candidate_id"], [])
        rows.sort(key=lambda r: (int(r["interior_count"]), int(r["atlas_position"])))
        expected = [
            (
                int(r["swift_id"]),
                r["atlas_id"],
                json.loads(r["swift_to_atlas"]),
                int(r["interior_count"]),
            )
            for r in rows
        ]
        actual = [
            (b["id"], b["atlas_id"], b["to_atlas_labels"], len(b["interior_vertices"]))
            for b in m["realizations"]
        ]
        _require(actual == expected, f"{m['case']} disagrees with {path.name}")


def _load(source, inputs):
    directory = source.is_dir()
    if not directory and not source.is_file():
        raise ValueError(f"No Swift input at {source}")
    folder = source if directory else source.parent
    if directory and (source / "results").is_dir():
        folder = source / "results"
    run = folder.parent if folder.name == "results" else folder
    raw_single = None if directory else source.read_bytes()
    single = None if directory else json.loads(raw_single)
    aggregate = isinstance(single, list)
    if aggregate:
        run = source.parent
    elif not directory:
        _require(isinstance(single, dict), "Expected one Swift decision or an export")
    # A single raw result normally has an identically named sibling input.
    if inputs is None:
        sibling = run / "inputs"
        if not aggregate and not sibling.is_dir():
            sibling = folder.parent / "inputs"
        if sibling.is_dir():
            inputs = sibling
            if not directory and not aggregate and (sibling / source.name).is_file():
                inputs = sibling / source.name
    originals = _input_index(Path(inputs)) if inputs is not None else None
    if aggregate:
        _require(single, "Empty positive export")
        exported = []
        for record in single:
            # A standalone export is self-contained. In a full run the
            # corresponding positive decisions can also be checked directly.
            raw = run / "results" / (str(record["case"]) + ".json")
            if raw.parent == run / "results" and originals is not None and raw.is_file():
                decision = _normalize(json.loads(raw.read_bytes()), originals)
                annotated = _normalize(record, originals, exported=True, k=decision["k"])
                exported.append(_annotate(decision, annotated))
            else:
                exported.append(_normalize(record, originals, exported=True))
        _check_atlas(exported, run / "comparison.csv")
        return exported

    files = sorted(folder.glob("*.json")) if directory else [source]
    _require(files, f"No JSON results in {folder}")
    manifest = run / "manifest.json"
    specs = (
        _index(json.loads(manifest.read_bytes()), "candidate_id") if manifest.is_file() else None
    )
    metadata = run / "realizations.json"
    exports = (
        _index(json.loads(metadata.read_bytes()), "candidate_id")
        if metadata.is_file() and metadata != source
        else None
    )
    hashes = run / "RESULTS.sha256"
    expected = {}
    if hashes.is_file():
        for line in hashes.read_text().splitlines():
            checksum, filename = line.split()
            key = Path(filename).name
            _require(key not in expected, f"Repeated result digest for {key}")
            expected[key] = checksum
        if directory:
            _require(expected.keys() == {p.name for p in files}, "Missing or extra result files")
    out = []
    for file in files:
        data = file.read_bytes() if directory else raw_single
        if expected:
            _require(
                expected.get(file.name) == sha256(data).hexdigest(), f"{file} SHA-256 mismatch"
            )
        result = single if not directory else json.loads(data)
        decision = _normalize(result, originals)
        cid = decision["candidate_id"]
        if specs is not None:
            _require(
                cid in specs
                and all(
                    result[k] == specs[cid][k]
                    for k in ("case", "input_sha256", "k")
                    if k in specs[cid]
                ),
                f"{file} disagrees with the run manifest",
            )
        if exports is not None:
            _require(
                (cid in exports) == bool(decision["proper_count"]),
                f"{file} export coverage mismatch",
            )
            if cid in exports:
                published = _normalize(exports[cid], originals, exported=True, k=decision["k"])
                decision = _annotate(decision, published)
        out.append(decision)
    if directory:
        ids = {r["candidate_id"] for r in out}
        if specs is not None:
            _require(ids == specs.keys(), "Missing or extra decisions relative to the manifest")
        if originals is not None and Path(inputs).is_dir():
            _require(
                ids == originals.keys(), "Input and result directories cover different candidates"
            )
        if exports is not None:
            _require(exports.keys() <= ids, "Unknown candidate in realization export")
    _check_atlas(out, run / "comparison.csv")
    return out


def read_maps(source, inputs=None):
    """Yield normalized maps after validating the entire input.

    Accept a Swift run, a directory of decisions, a single decision or an
    all-001 style positive export. Supply the original input file, JSONL or
    directory if the raw decisions have no sibling inputs directory.
    """
    try:
        maps = _load(Path(source).resolve(), inputs)
        _index(maps, "candidate_id")
        _index(maps, "case")
        _index((b for r in maps for b in r["realizations"] if "atlas_id" in b), "atlas_id")
    except (KeyError, TypeError, AttributeError, OSError, OverflowError, ValueError) as exc:
        raise ValueError(f"{source} invalid Swift input ({exc})") from exc
    yield from maps
