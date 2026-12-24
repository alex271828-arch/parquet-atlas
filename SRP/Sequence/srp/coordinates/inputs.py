"""Bind settled Swift decisions to complete sets of original labelled maps."""

import json
import math
import re
from hashlib import sha256
from pathlib import Path
from typing import NamedTuple

from srp.maps import Map

SCHEMA = "swift-coordinates-v1"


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


def _input_index(path):
    """Support JSON inputs and the original one-record-per-line Filter catalogues."""
    out = {}
    files = sorted(path.glob("*.json")) if path.is_dir() else [path]
    for f in files:
        raw = f.read_bytes()
        rows = raw.splitlines() if f.suffix == ".jsonl" else (raw,)
        for row in rows:
            m = Map.read(row)
            _require(m.candidate_id not in out, "Duplicate input map")
            out[m.candidate_id] = (m.input_sha256, list(m.labels), m.dense(), m.case)
    _require(out, f"No input face lists in {path}")
    return out


def _permutation(values, n):
    return (
        isinstance(values, list)
        and all(type(v) is int for v in values)
        and sorted(values) == list(range(n))
    )


def _body(b, n):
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
    _require(
        boxed != ("coordinates" in b), "Expected exactly one Swift coordinate representation"
    )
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


def _normalize(record, inputs):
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
    _require(record["schema"] == "universal-swift-v1", f"{name} unsupported Swift schema")
    status = record["status"]
    _require(
        status in ("COMPLETE", "EMPTY") and record["global_search_complete"] is True,
        f"{name} {status}, no complete decision",
    )
    _require(cid in inputs, f"{name} no input matching candidate_id {cid}")
    expected, labels, faces, case = inputs[cid]
    _require(digest == expected, f"{name} input SHA-256 mismatch")
    _require(
        record["input_labels"] == labels
        and all(type(v) in (int, str) for v in record["input_labels"]),
        f"{name} input labels mismatch",
    )
    _require(record["case"] == case, "Incorrect case label")
    seeds = record["k"]
    _require(type(seeds) is int and 0 <= seeds <= 3, f"{name} invalid hinge count")
    entries = record["realizations"]
    count = record["proper_count"]
    _require(
        isinstance(entries, list)
        and type(count) is int
        and len(entries) == count
        and (status == "COMPLETE") == bool(count),
        f"{name} inconsistent class count",
    )
    bodies = [_body(entry, len(labels)) for entry in entries]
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


def _load(source, inputs):
    directory = source.is_dir()
    if not directory and not source.is_file():
        raise ValueError(f"No Swift input at {source}")
    folder = source if directory else source.parent
    if directory and (source / "results").is_dir():
        folder = source / "results"
    run = folder.parent if folder.name == "results" else folder
    if inputs is None:
        inputs = run / "inputs"
        if not inputs.is_dir():
            inputs = folder.parent / "inputs"
        if not directory and (inputs / source.name).is_file():
            inputs = inputs / source.name
    _require(Path(inputs).exists(), "Supply original Swift face lists with --inputs")
    originals = _input_index(Path(inputs))
    files = sorted(folder.glob("*.json")) if directory else [source]
    _require(files, f"No JSON results in {folder}")
    manifest = run / "manifest.json"
    specs = (
        _index(json.loads(manifest.read_bytes()), "candidate_id")
        if manifest.is_file()
        else None
    )
    hashes = run / "RESULTS.sha256"
    expected = None
    if hashes.is_file():
        expected = {}
        for line in hashes.read_text().splitlines():
            checksum, filename = line.split()
            key = Path(filename).name
            _require(key not in expected, f"Repeated result digest for {key}")
            expected[key] = checksum
        if directory:
            _require(
                expected.keys() == {p.name for p in files}, "Missing or extra result files"
            )
    out = []
    for file in files:
        data = file.read_bytes()
        if expected is not None:
            _require(
                expected.get(file.name) == sha256(data).hexdigest(), f"{file} SHA-256 mismatch"
            )
        result = json.loads(data)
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
        out.append(decision)
    if directory:
        ids = {r["candidate_id"] for r in out}
        if specs is not None:
            _require(ids == specs.keys(), "Missing or extra decisions relative to the manifest")
        _require(
            ids == originals.keys(), "Input and result directories cover different candidates"
        )
    return out


def read_maps(source, inputs=None, cases=None):
    """Validate coverage before selecting cases. Tie order and Swift IDs are preserved."""
    try:
        maps = _load(Path(source).resolve(), inputs)
        _index(maps, "candidate_id")
        by_case = _index(maps, "case")
    except (KeyError, TypeError, AttributeError, OSError, OverflowError, ValueError) as exc:
        raise ValueError(f"{source} invalid Swift input ({exc})") from exc
    if cases:
        missing = set(cases) - by_case.keys()
        if missing:
            raise ValueError(f"Unknown map(s) {sorted(missing)}")
        selected = set(cases)
        maps = [m for m in maps if m["case"] in selected]
    yield from sorted(maps, key=_map_key)


def _map_key(m):
    hit = re.fullmatch(r"(\d+)FDE(\d+)", m["case"])
    return (0, *map(int, hit.groups())) if hit else (1, m["case"])


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


def selection(maps):
    """Identify the full set of sources, including EMPTY maps and realization order."""
    keys = [
        (
            m["candidate_id"],
            m["input_sha256"],
            m["case"],
            m["status"],
            m["k"],
            [digest(b) for b in m["realizations"]],
        )
        for m in maps
    ]
    return {"schema": SCHEMA, "selection": digest(keys)}


def identifier(m, b):
    return f"{m['case']}-{b['id']}"


class TableJob(NamedTuple):
    metadata: dict
    faces: list
    body: dict
    path: Path | None


def table_job(m, b, folder):
    """Bind one labelled realization to its exact Swift record and destination."""
    metadata = {
        "schema": SCHEMA,
        "case": m["case"],
        "candidate_id": m["candidate_id"],
        "input_sha256": m["input_sha256"],
        "k": m["k"],
        "identifier": identifier(m, b),
        "swift_id": b["id"],
        "interior_vertices": b["interior_vertices"],
        "input_labels": m["input_labels"],
        "source_sha256": digest(b),
    }
    path = folder / (metadata["identifier"] + ".json") if folder else None
    return TableJob(metadata, m["faces"], b, path)


def cached(job):
    """Validate a published table against its source and content digests."""
    metadata, _, _, path = job
    if not path or not path.is_file():
        return None
    data = json.loads(path.read_bytes())
    if any(data.get(k) != v for k, v in metadata.items()):
        raise ValueError(f"Incompatible input or version for {path}")
    checksum = data.pop("table_sha256", None)
    if not checksum or digest(data) != checksum:
        raise ValueError(f"Corrupt coordinate table {path}")
    data["table_sha256"] = checksum
    return data
