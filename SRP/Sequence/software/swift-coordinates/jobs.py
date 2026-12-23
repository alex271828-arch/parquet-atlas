"""Parallel, resumable generation. A completed table is published atomically."""

import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import monotonic

VERSION = "swift-coordinates-v1"


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    ).hexdigest()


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


def identifier(m, b):
    return b.get("atlas_id", f"{m['case']}-{b['id']}")


def table_job(m, b, folder):
    metadata = {
        "schema": VERSION,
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
    if "atlas_id" in b:
        metadata.update(atlas_id=b["atlas_id"], to_atlas_labels=b["to_atlas_labels"])
    path = folder / f"{m['case']}-{b['id']}.json" if folder else None
    return metadata, m["faces"], b, path


def cached(job):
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


def compute(job):
    from engine import generate

    metadata, faces, body, path = job
    table = dict(metadata, **generate(faces, body))
    table["table_sha256"] = digest(table)
    if path:
        atomic(path, json.dumps(table, indent=2, allow_nan=False) + "\n")
    return table


def run(work, workers, verbose=False):
    tables = {}
    pending = []
    start = monotonic()
    for job in work:
        old = cached(job)
        if old is None:
            pending.append(job)
        else:
            tables[old["identifier"]] = old
    if verbose:
        print(
            f"{len(work)} realizations, {len(tables)} already processed, {workers} workers",
            file=sys.stderr,
            flush=True,
        )
    # Start expensive cases early to reduce the tail of a batch.
    pending.sort(key=lambda job: ("coordinate_boxes" not in job[2], -len(job[2]["vertex_order"])))
    if pending:
        errors = []
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {pool.submit(compute, j): j[0] for j in pending}
            for f in as_completed(futures):
                meta = futures[f]
                name = meta["identifier"]
                try:
                    tables[name] = f.result()
                except Exception as exc:
                    if len(work) == 1:
                        raise
                    message = (
                        f"{meta['case']}-{meta['swift_id']} ({name}) {type(exc).__name__} {exc}"
                    )
                    errors.append(message)
                    print(message, file=sys.stderr, flush=True)
                if verbose and (len(tables) % 50 == 0 or len(tables) == len(work)):
                    print(
                        f"{len(tables)}/{len(work)} in {monotonic() - start:.1f} s",
                        file=sys.stderr,
                        flush=True,
                    )
        if errors:
            raise ArithmeticError(
                f"{len(errors)} unsuccessful tables. First failure was {errors[0]}"
            )
    if len(tables) != len(work):
        raise ValueError("Duplicate realization identifiers")
    return tables
