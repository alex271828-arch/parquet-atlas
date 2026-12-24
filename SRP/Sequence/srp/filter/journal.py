"""Filter's persistent record, from verified Census rows to ordered survivor files.

The parent process owns the SQLite journal. Workers receive face lists and a
decision function, never a database handle. Only committed spans are skipped
on resume. Publication accounts for each parent in its original order.
"""

import hashlib
import json
import multiprocessing as mp
import os
import signal
import sqlite3
import time
import zlib
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import ExitStack
from functools import partial
from pathlib import Path

STAGES = ("F", "FE", "FDE")
CHUNK = dict(F=32, FE=1, FDE=1)
ROOT = Path(__file__).resolve().parent
VERSION = "2.1"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for buf in iter(lambda: f.read(2**20), b""):
            h.update(buf)
    return h.hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def save(path, obj):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")
    temp.replace(path)


def resolve(source, n):
    path = source.expanduser().resolve()
    if path.is_file() and path.name == "candidates.jsonl":
        path = path.parent
    if (path / "run.json").is_file():
        path = path / f"pass-{n:02}"
    if path.name != f"pass-{n:02}":
        raise ValueError(f"Select the Census 2.0 run root or its pass-{n:02} directory")
    return path


def bind(folder, n):
    path = folder / "candidates.jsonl"
    run = read(folder.parent / "run.json")
    receipt = folder.parent / "receipts" / (folder.name + ".json")
    if not receipt.is_file():
        raise ValueError("Census has not verified this pass. Missing " + str(receipt))
    stage = read(receipt)
    report = stage["report"]
    summary = read(folder / "summary.json")
    if (
        run["version"] != "2.0"
        or n not in run["plan"]
        or stage["run_id"] != run["run_id"]
        or stage["stage"] != n
        or report["pass_number"] != n
        or summary["pass_number"] != n
        or summary["enumeration_exhausted"] is not True
        or report["enumeration_exhausted"] is not True
        or report["topology"] is not True
        or report["unique_ids"] is not True
        or not summary["candidates"]
        or summary["candidates"] != report["candidates"]
        or sha(folder / "summary.json") != stage["evidence"]["summary.json"]
    ):
        raise ValueError("Census summary, receipt and run identity disagree or are incomplete")
    digest = sha(path)
    if summary["catalogue_sha256"] != digest or report["catalogue_sha256"] != digest:
        raise ValueError("Census file differs from its verified digest")
    return dict(
        pass_number=n,
        run_id=run["run_id"],
        records=summary["candidates"],
        sha256=digest,
        receipt_sha256=sha(receipt),
    )


def sources():
    """Bind the journal to Filter and the common command-line settings."""
    package = ROOT.parent.parent
    files = [package / "filter", ROOT.parent / "cli.py", ROOT.parent / "native.py"]
    files.extend(p for p in ROOT.iterdir() if p.suffix in {".py", ".cpp", ".hpp"})
    return {str(p.relative_to(package)): sha(p) for p in sorted(files)}


def read_row(line, n, stage):
    row = json.loads(line)
    faces = row["faces"]
    if row["schema"] != "srp-closed-candidate-v1" or not faces:
        raise ValueError("invalid Census record")
    expected = hashlib.sha256(repr((-1, tuple(map(tuple, faces)))).encode("ascii")).hexdigest()
    if row["candidate_id"] != expected:
        raise ValueError("candidate ID differs from the face list")
    if stage == "F":
        counts = Counter(map(len, faces))
        if min(counts) < 3 or max(counts) != n or (n in (8, 10) and counts.keys() & {7, 9}):
            raise ValueError("faces outside pass alphabet")
        if any(f"{n}{s}" in row for s in STAGES):
            raise ValueError("input already has Filter labels")
        nv = row["vertex_count"]
        if (
            not isinstance(nv, int)
            or nv < 4
            or nv > sum(map(len, faces))
            or row["edge_count"] * 2 != sum(map(len, faces))
            or nv - row["edge_count"] + len(faces) != 2
            or row["face_count"] != len(faces)
            or row["face_counts"] != {str(k): v for k, v in counts.items()}
            or any(
                len(set(f)) != len(f) or any(type(v) is not int or not 0 <= v < nv for v in f)
                for f in faces
            )
            or {v for f in faces for v in f} != set(range(nv))
        ):
            raise ValueError("invalid Census vertex labels or counts")
    return row


# Journal and publication.


def init(db, config):
    db.executescript("""
        PRAGMA journal_mode=WAL;
        PRAGMA synchronous=NORMAL;
        PRAGMA cache_size=-65536;
        CREATE TABLE config(json TEXT NOT NULL);
        CREATE TABLE stages(stage TEXT PRIMARY KEY, total INTEGER, done INTEGER DEFAULT 0,
             kept INTEGER DEFAULT 0, elapsed REAL DEFAULT 0, sha TEXT, proof_sha TEXT);
        CREATE TABLE decisions(stage TEXT, ordinal INTEGER, id BLOB, pos INTEGER, excluded INTEGER,
             reason TEXT, proof BLOB, PRIMARY KEY(stage,ordinal), UNIQUE(stage,id)) WITHOUT ROWID;
        CREATE TABLE chunks(stage TEXT, first INTEGER, stop INTEGER, end_offset INTEGER,
             PRIMARY KEY(stage,first)) WITHOUT ROWID;
    """)
    with db:
        db.execute("INSERT INTO config VALUES(?)", (encode(config),))


def settings(db):
    return json.loads(db.execute("SELECT json FROM config").fetchone()[0])


def bind_runtime(db, stage, tools, replay=False):
    """Record each stage's environment before accepting its first batch.

    An interrupted stage must resume with the same tools. Replay may use a
    subset, for instance the integer checker for a linear witness.
    """
    config = settings(db)
    runtimes = config["runtime"]
    if stage in runtimes:
        saved = runtimes[stage]
        if (not replay and saved != tools) or any(saved.get(k) != v for k, v in tools.items()):
            raise ValueError(f"Runtime mismatch for {stage}. Use the original environment.")
    elif replay or db.execute("SELECT 1 FROM stages WHERE stage=?", (stage,)).fetchone():
        raise ValueError(f"Missing runtime for {stage}")
    else:
        runtimes[stage] = tools
        with db:
            db.execute("UPDATE config SET json=?", (encode(config),))


def status(db):
    cfg = settings(db)
    stages = db.execute("SELECT * FROM stages").fetchall()
    if any(row[1] and row[0] not in cfg["runtime"] for row in stages):
        raise ValueError("Missing stage runtime")
    return dict(
        run_id=cfg["run_id"],
        pass_number=cfg["source"]["pass_number"],
        census_run_id=cfg["source"]["run_id"],
        stages={
            stage: dict(
                parents=total,
                processed=done,
                retained=kept,
                excluded=done - kept,
                published=bool(sha),
                sha256=sha,
                decisions_sha256=proof,
                seconds=round(elapsed, 3),
                maps_per_second=round(done / elapsed, 2) if elapsed else None,
            )
            for stage, total, done, kept, elapsed, sha, proof in stages
        },
    )


def catalogue(out, n, stage):
    return out / f"{n}{stage}.jsonl"


def parent(folder, out, n, stage):
    if stage == "F":
        return folder / "candidates.jsonl"
    return catalogue(out, n, STAGES[STAGES.index(stage) - 1])


def run_stage(db, source, out, n, stage, total, parent_sha, workers, evaluate):
    path = catalogue(out, n, stage)
    with db:
        db.execute("INSERT OR IGNORE INTO stages(stage,total) VALUES(?,?)", (stage, total))
    row = db.execute(
        "SELECT total,done,kept,elapsed,sha FROM stages WHERE stage=?", (stage,)
    ).fetchone()
    if row[0] != total:
        raise ValueError("Stage population changed")
    if row[4]:
        if sha(path) != row[4]:
            raise ValueError("Published stage file changed")
        # The SQLite commit precedes the atomic report rename. A process can
        # stop between the two without losing any geometric decisions.
        report_path = out / f"{n}{stage}.json"
        if not report_path.exists():
            _, _, reasons = publish(db, source, path, n, stage, parent_sha, verify=True)
            save(report_path, report(db, stage, reasons))
        return row[2], row[4]
    if total and row[1] < total:
        print(f"{n}{stage}  starting at {row[1]:,}/{total:,}")
        scan(
            db,
            stage,
            n,
            source,
            min(workers, (total + CHUNK[stage] - 1) // CHUNK[stage]),
            row[:4],
            evaluate,
        )
    kept, checksum, reasons = publish(db, source, path, n, stage, parent_sha)
    save(out / f"{n}{stage}.json", report(db, stage, reasons))
    print(f"{n}{stage}  {total:,} parents  {kept:,} retained  {total - kept:,} excluded")
    return kept, checksum


def parent_tasks(db, stage, n, source, count):
    # Resume directly across committed spans. In-flight spans at interruption
    # are absent and get recomputed, independent of worker completion order.
    with source.open("rb") as stream:
        first = 1
        while first <= count:
            prior = db.execute(
                "SELECT stop,end_offset FROM chunks WHERE stage=? AND first=?", (stage, first)
            ).fetchone()
            if prior:
                stop, end = prior
                if not first < stop <= count + 1 or end <= stream.tell():
                    raise ValueError("Invalid chunk boundary")
                first = stop
                stream.seek(end)
                continue
            offset = stream.tell()
            # Large records tend to occur consecutively. Send those one at
            # a time to avoid putting a whole family on the same worker.
            lines = []
            for _ in range(min(CHUNK[stage], count - first + 1)):
                line = stream.readline()
                if len(line) >= 1200:
                    if lines:
                        stream.seek(-len(line), 1)
                    else:
                        lines.append(line)
                    break
                lines.append(line)
            if not lines[-1]:
                raise ValueError("Truncated parent catalogue")
            yield stage, n, first, offset, lines
            first += len(lines)
        if stream.read(1):
            raise ValueError("Unexpected additional parent rows")


def scan(db, stage, n, source, workers, info, evaluate):
    total, done, kept, previous = info
    clock = last = logged = time.monotonic()
    saved = 0

    def commit():
        with db:
            db.execute(
                "UPDATE stages SET done=?,kept=?,elapsed=? WHERE stage=?",
                (done, kept, previous + time.monotonic() - clock, stage),
            )

    tasks = parent_tasks(db, stage, n, source, total)
    for first, end, rows in jobs(partial(process, evaluate=evaluate), tasks, workers):
        try:
            db.executemany("INSERT INTO decisions VALUES(?,?,?,?,?,?,?)", rows)
        except sqlite3.IntegrityError as exc:
            raise ValueError(f"Duplicate row or candidate ID near parent {first}") from exc
        stop = first + len(rows)
        db.execute("INSERT INTO chunks VALUES(?,?,?,?)", (stage, first, stop, end))
        done += len(rows)
        kept += sum(1 - row[4] for row in rows)
        saved += len(rows)
        now = time.monotonic()
        if saved >= 512 or now - last >= 1:
            commit()
            saved = 0
            last = now
        if now - logged >= 15:
            rate = done / (previous + now - clock)
            print(
                f"{n}{stage}  {done:,}/{total:,}  kept {kept:,}  {rate:.2f} maps/s"
                f"  estimated {(total - done) / rate / 3600:.2f} h left in this stage"
            )
            logged = now
    if done != total:
        raise ValueError("Unfinished batch population")
    commit()


def publish(db, source, path, n, stage, parent_sha, verify=False):
    """Account for every parent in order, hash every decision and keep original labels."""
    total, done, kept, sha_out, sha_proofs = db.execute(
        "SELECT total,done,kept,sha,proof_sha FROM stages WHERE stage=?", (stage,)
    ).fetchone()
    if total != done or (verify and not sha_out):
        raise ValueError(f"Incomplete stage {n}{stage}")
    records = iter(
        db.execute(
            "SELECT ordinal,id,pos,excluded,reason,proof FROM decisions WHERE stage=? ORDER BY ordinal",
            (stage,),
        )
    )
    original, output, proofs = (hashlib.sha256() for _ in range(3))
    counts = Counter()
    tmp = path.with_suffix(".jsonl.tmp")
    pos = seen = survived = 0
    with ExitStack() as stack:
        f = stack.enter_context(source.open("rb"))
        g = stack.enter_context(path.open("rb") if verify else tmp.open("wb"))
        for seen, line in enumerate(f, 1):
            original.update(line)
            item = next(records, None)
            if item is None:
                raise ValueError("Missing parent decision")
            i, key, offset, excluded, reason, blob = item
            row = json.loads(line)
            if (
                seen != i
                or row["candidate_id"] != key.hex()
                or offset != pos
                or excluded not in (0, 1)
            ):
                raise ValueError(f"Invalid binding at {stage} parent row {seen}")
            pos += len(line)
            evidence = unpack(blob)
            if (
                evidence["excluded"] is not bool(excluded)
                or evidence.get("stage", evidence["reason"]) != reason
            ):
                raise ValueError(f"Verdict mismatch at {stage} parent row {seen}")
            proofs.update(key + bytes([excluded]) + len(blob).to_bytes(8, "big") + blob)
            counts[("reject/" if excluded else "keep/") + reason] += 1
            if excluded:
                continue
            survived += 1
            row[f"{n}{stage}"] = f"{n}{stage}{survived}"
            data = (encode(row) + "\n").encode("ascii")
            if verify:
                if g.readline() != data:
                    raise ValueError(f"Changed output at {stage} survivor {survived}")
            else:
                g.write(data)
            output.update(data)
        if (
            seen != total
            or kept != survived
            or next(records, None) is not None
            or original.hexdigest() != parent_sha
        ):
            raise ValueError("Parent digest, decision count or retention mismatch")
        if verify:
            if g.read(1) or output.hexdigest() != sha_out or proofs.hexdigest() != sha_proofs:
                raise ValueError(f"Stage {stage} digest mismatch")
        else:
            g.flush()
            os.fsync(g.fileno())
    if not verify:
        tmp.replace(path)
        with db:
            db.execute(
                "UPDATE stages SET sha=?,proof_sha=? WHERE stage=?",
                (output.hexdigest(), proofs.hexdigest(), stage),
            )
    return kept, output.hexdigest(), dict(counts)


def report(db, stage, reasons):
    return dict(stage=stage, **status(db)["stages"][stage], reasons=reasons)


# Bounded worker pools and evidence encoding.


def encode(value):
    return json.dumps(value, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def init_worker():
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def jobs(function, inputs, workers):
    """Bound resident work. Commit completed chunks without waiting for slow siblings."""
    if workers == 1:
        for job in inputs:
            yield function(job)
        return
    pool = ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn"), initializer=init_worker)
    pending = set()
    it = iter(inputs)
    try:
        while True:
            while len(pending) < 3 * workers:
                job = next(it, None)
                if job is None:
                    break
                pending.add(pool.submit(function, job))
            if not pending:
                return
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for item in done:
                yield item.result()
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


def pack(data):
    raw = encode(data).encode()
    return b"Z" + zlib.compress(raw, 1) if len(raw) > 384 else b"J" + raw


def unpack(blob):
    if blob[:1] not in (b"J", b"Z"):
        raise ValueError("invalid decision format")
    return json.loads(zlib.decompress(blob[1:]) if blob[:1] == b"Z" else blob[1:])


def process(task, *, evaluate):
    stage, n, first, offset, lines = task
    decisions = []
    for number, line in enumerate(lines, first):
        try:
            row = read_row(line, n, stage)
            verdict = evaluate(stage, row["faces"])
            decisions.append(
                (
                    stage,
                    number,
                    bytes.fromhex(row["candidate_id"]),
                    offset,
                    int(verdict["excluded"]),
                    verdict.get("stage", verdict["reason"]),
                    pack(verdict),
                )
            )
            offset += len(line)
        except Exception as exc:
            raise RuntimeError(f"{n}{stage} parent row {number}: {exc}") from exc
    return first, offset, decisions


def replay_batch(task, *, reproduce):
    stage, n, rows = task
    for line, candidate, proof in rows:
        row = read_row(line, n, stage)
        if candidate.hex() != row["candidate_id"] or not reproduce(
            stage, row["faces"], unpack(proof)
        ):
            raise ValueError(f"Unreproduced {stage} rejection for {candidate.hex()}")
    return len(rows)


def rejection_types(db, stage, which):
    """Identify which checks a replay needs without loading the geometry code."""
    sql = "SELECT DISTINCT reason FROM decisions WHERE stage=? AND excluded=1"
    args = (stage,)
    if which != "all":
        sql += " AND id=?"
        args += (bytes.fromhex(which),)
    return {row[0] for row in db.execute(sql, args)}


def replays(db, stage, source, n, workers, which, reproduce):
    """Fetch by stored byte offset. A replay must reproduce a genuine exclusion."""
    sql = "SELECT id,pos,proof FROM decisions WHERE stage=? AND excluded=1"
    params = (stage,)
    if which != "all":
        sql += " AND id=?"
        params += (bytes.fromhex(which),)
    rows = db.execute(sql + " ORDER BY ordinal", params)
    count = 0
    with source.open("rb") as stream:

        def tasks():
            while batch := rows.fetchmany(24 if stage == "F" else 1):
                records = []
                for key, pos, proof in batch:
                    stream.seek(pos)
                    records.append((stream.readline(), key, proof))
                yield stage, n, records

        jobs_count = db.execute("SELECT done-kept FROM stages WHERE stage=?", (stage,)).fetchone()[
            0
        ]
        batches = (jobs_count + 23) // 24 if stage == "F" else jobs_count
        for length in jobs(
            partial(replay_batch, reproduce=reproduce),
            tasks(),
            1 if which != "all" else max(1, min(workers, batches)),
        ):
            count += length
    return count
