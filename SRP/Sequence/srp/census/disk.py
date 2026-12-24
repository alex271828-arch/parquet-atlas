"""Prove collar exclusions, then grow and merge complementary disks.

Each cyclic word at the marked face specifies one vertex link. Compatible
cycles, up to rotations and reversal, are the roots of the census. Each root
needs a replayable geometric exclusion or an exhaustion receipt from disks.cpp.

The geometric tests use outward-rounded integer intervals. A pair (a, b)
represents [a/S, b/S]. Only contradictions exclude a root. A failed bound
or a branch limit leaves the root for the next test or disk enumeration.
"""

import hashlib
import json
import multiprocessing
import os
import shutil
import signal
import subprocess
import sys
import time
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import combinations, islice
from math import isqrt
from pathlib import Path

from .census import bind, digest, save, sources
from .combinatorics import (
    angular_domain,
    exposed_interval,
    marked_graph,
    record,
    reduce_links,
    sizes,
)
from .verify import check_disk_receipt

HERE = Path(__file__).resolve().parent
GATE_CHUNK = 8


def enumerate_pass(n, work, workers, run_id, seconds=None):
    """Certify impossible collars, grow the rest, then canonicalize and merge."""
    config = dict(engine="census-disks", marked_face=n, run_id=run_id, sources=sources((n,)))
    bind(work / "configuration.json", config)
    data = prepare(work, n)
    progress = Progress(work, data, seconds or 0.0)
    saved = {s: signal.signal(s, progress.interrupt) for s in (signal.SIGINT, signal.SIGTERM)}
    try:
        progress.report("collar tests", force=True)
        rejected, retained = screen(work, data, workers, progress)
        progress.report("disk growth", force=True, geometry_excluded_collars=len(rejected))
        done = enumerate_disks(work, retained, workers, progress)
        progress.report("export", force=True)
        count, sha = export(work, data, done, workers, progress)
    finally:
        for signum, handler in saved.items():
            signal.signal(signum, handler)
    covered = done | rejected
    total = len(data["cycles"])
    complete = covered == set(range(total)) and not (done & rejected)
    summary = dict(
        progress.common,
        exhausted_collars=len(covered),
        open_collars=total - len(covered),
        disk_exhausted_collars=len(done),
        geometry_excluded_collars=len(rejected),
        enumeration_exhausted=complete,
        candidates=count,
        catalogue_sha256=sha,
        wall_seconds=round(time.monotonic() - progress.start, 2),
        run_state="complete" if complete else "paused",
    )
    save(work / "status.json", summary)
    save(work / "summary.json", summary)
    print(json.dumps(summary), flush=True)
    return summary


# Collar inventory and native input tables


def prepare(work, n):
    # Reconstruct the arithmetic tables on every invocation. The per-root
    # receipts below bind to their ordering through the source configuration.
    data = domain(n)
    prepare_tables(work, data)
    save(work / "collars.json", data)
    binary = work / "disks"
    fingerprint = work / "build.json"
    cxx = os.environ.get("CXX", "c++")
    if not (
        binary.is_file()
        and fingerprint.is_file()
        and json.loads(fingerprint.read_text()) == {"compiler": cxx, "sha256": digest(binary)}
    ):
        temp = work / "disks.tmp"
        subprocess.run(
            [cxx, "-O3", "-std=c++17", str(HERE / "disks.cpp"), "-o", str(temp)], check=True
        )
        temp.replace(binary)
        save(fingerprint, {"compiler": cxx, "sha256": digest(binary)})
    for name in ("gates", "coverage", "raw"):
        (work / name).mkdir(exist_ok=True)
    return data


def domain(n):
    """Construct all root collars from the pass alphabet."""
    data = link_domain(n)
    states, _, edges = marked_graph(data["links"], n)
    successors = [[j for j in range(len(states)) if mask >> j & 1] for mask in edges]
    data.update(states=states, cycles=list(inventory(states, successors)))
    return data


def link_domain(n):
    """The least positive defect bounds the total vertex count by Gauss–Bonnet."""
    reduced = n in (8, 10)
    alphabet = sizes(n)
    angle_unit, angles, links = angular_domain(alphabet)
    if reduced:
        links, _ = reduce_links(links)
    links = sorted(links, key=lambda w: (len(w), w))
    least_defect = min(2 * angle_unit - sum(angles[v] for v in w) for w in links)
    return dict(
        n=n,
        reduced_links=reduced,
        sizes=alphabet,
        scale=angle_unit,
        vertex_bound=4 * angle_unit // least_defect,
        links=links,
    )


def inventory(states, successors):
    """Enumerate cyclic lists of compatible links modulo the dihedral group."""
    n = states[0][0]
    reflected = [states.index((w[0], *w[:0:-1])) for w in states]

    def visit(path):
        if len(path) == n:
            if path[0] in successors[path[-1]]:
                rev = tuple(reflected[i] for i in reversed(path))
                if all(path <= q[i:] + q[:i] for q in (path, rev) for i in range(n)):
                    yield path
            return
        for j in successors[path[-1]]:
            if j >= path[0]:
                yield from visit(path + (j,))

    for i in range(len(states)):
        yield from visit((i,))


def prepare_tables(work, data):
    """Serialize oriented links, two-ended edge compatibility and collar roots."""
    oriented = sorted(
        {
            w[i:] + w[:i]
            for link in data["links"]
            for w in (link, link[::-1])
            for i in range(len(w))
        }
    )
    indices = {w: i for i, w in enumerate(oriented)}
    tmp = work / "domain.txt.tmp"
    with tmp.open("w") as f:
        print(data["scale"], len(oriented), file=f)
        for w in oriented:
            print(len(w), *w, file=f)
        for w in oriented:
            left = exposed_interval(*w[:2], w[2:])
            row = []
            for o in oriented:
                if w[:2] != o[1::-1]:
                    row.append(0)
                    continue
                right = exposed_interval(*w[:2], o[2:])
                row.append(int(max(left[0], right[0]) <= min(left[1], right[1])))
            print(*row, file=f)
        print(len(data["cycles"]), file=f)
        for root in data["cycles"]:
            print(*(indices[data["states"][i]] for i in root), file=f)
    tmp.replace(work / "domain.txt")


# Screening, disk growth and canonical export


def screen(work, data, workers, progress):
    """Partition the tested roots and check every geometric exclusion on resume."""
    total = len(data["cycles"])

    def path(start):
        return work / "gates" / f"{start}.json"

    prior = {start for start in range(0, total, GATE_CHUNK) if path(start).exists()}

    def tasks():
        for start in range(0, total, GATE_CHUNK):
            if progress.stop():
                return
            if start in prior:
                continue
            batch = []
            for root in range(start, min(start + GATE_CHUNK, total)):
                words = [data["states"][i] for i in data["cycles"][root]]
                batch.append((root, words))
            yield batch

    for rows in ordered_pool(
        gate_batch, tasks(), min(workers, (total + GATE_CHUNK - 1) // GATE_CHUNK)
    ):
        save(path(rows[0]["root"]), rows)
        progress.report("collar tests")
    rejected, retained = set(), set()
    certs = work / "collar-certificates.jsonl"
    temp = certs.with_suffix(".tmp")
    with temp.open("w") as fp:
        for start in range(0, total, GATE_CHUNK):
            if not path(start).exists():
                if not progress.stop():
                    raise ValueError(f"Missing collar tests from index {start}")
                continue
            rows = json.loads(path(start).read_text())
            if [row["root"] for row in rows] != list(
                range(start, min(start + GATE_CHUNK, total))
            ):
                raise ValueError(f"Inconsistent collar indices at {start}")
            for row in rows:
                if row["excluded"]:
                    if not row["certificate"]:
                        raise ValueError("Geometric exclusion without a certificate")
                    # Workers replay new exclusions. Check each stored proof again on resume.
                    if start in prior:
                        words = [data["states"][i] for i in data["cycles"][row["root"]]]
                        if not replay_collar(words, row["certificate"]):
                            raise ValueError("Resumed collar certificate failed replay")
                    rejected.add(row["root"])
                    print(json.dumps(row, separators=(",", ":")), file=fp)
                else:
                    retained.add(row["root"])
    temp.replace(certs)
    return rejected, retained


def gate_batch(job):
    results = []
    for root, words in job:
        verdict = check_collar(words)
        if verdict["excluded"] and not replay_collar(words, verdict["certificate"]):
            raise RuntimeError(f"Collar certificate failed replay for root {root}")
        results.append(dict(root=root, **verdict))
    return results


# The worker checks for an idle peer only after this many new nodes.
SHARE_INTERVAL = 25_000
OFFERED = 3  # Worker exit code after a checkpoint with suggested split points.


def enumerate_disks(work, retained, workers, progress):
    """Process retained collars in C++ workers and check their receipts."""
    grow(work, sorted(retained - completed(work, retained)), workers, progress)
    return completed(work, retained)


def endpoints(starts):
    """Part numbers are permanent. Their order in the search is lexicographic."""
    indices = sorted(range(len(starts)), key=starts.__getitem__)
    if len(starts) < 2 or starts[0] or len(set(starts)) != len(starts):
        raise ValueError("Invalid disk partition")
    for i, j in zip(indices, indices[1:] + [0]):
        yield i, starts[i], starts[j]


def path_text(path):
    return " ".join(map(str, path)) or "-"


def subdivide(work, root, part, low, high, key, starts, spare):
    """Divide only the unvisited suffix. The donor keeps its cursor and journal."""
    cursor = tuple(map(int, key.with_suffix(".cursor").read_text().split()[2:]))
    offer = key.with_suffix(".offer")
    paths = [tuple(map(int, row.split())) for row in offer.read_text().splitlines()]
    offer.unlink()
    # Shallow siblings generally carry more work. Every cut is strictly
    # beyond the cursor, so the donor's committed prefix stays in its range.
    paths.sort(key=len)
    cuts = sorted(paths[:spare])
    if not cuts:
        return [(root, part, low, high)]
    if (
        cursor < low or cuts[0] <= cursor or (high and cuts[-1] >= high)
        or len(set(cuts)) != len(cuts)
    ):
        raise ValueError("Split outside the unvisited search")
    folder = work / "parts" / str(root)
    if part is None:
        # Until the first plan is committed the unsplit journal is authoritative.
        folder.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(work / "raw" / f"{root}.jsonl", folder / "0.jsonl")
        for suffix in (".cursor", ".cover-prunes"):
            if key.with_suffix(suffix).exists():
                shutil.copyfile(key.with_suffix(suffix), folder / ("0" + suffix))
        starts[root] = [()]
        part = 0
    plan = starts[root]
    ids = [part, *range(len(plan), len(plan) + len(cuts))]
    plan.extend(cuts)
    save(folder / "plan.json", [path_text(p) for p in plan])
    return [(root, i, a, b) for i, a, b in zip(ids, [low, *cuts], [*cuts, high], strict=True)]


def finish_parts(work, root, starts):
    """Check every claimed interval before publishing the collar to other workers."""
    folder = work / "parts" / str(root)
    key = work / "coverage" / str(root)
    journal = work / "raw" / f"{root}.jsonl"
    proof = key.with_suffix(".cover-prunes")
    raw_tmp, log_tmp = journal.with_suffix(".tmp"), key.with_suffix(".log")
    nodes = 0
    receipts = []
    with raw_tmp.open("wb") as out, log_tmp.open("w") as log:
        for i, low, high in endpoints(starts):
            part = folder / str(i)
            line = part.with_suffix(".done").read_text()
            totals, a, b = line.rstrip("\n").split("\t")
            count, length = map(int, totals.split())
            if (a, b) != (path_text(low), path_text(high)):
                raise ValueError(f"Wrong interval for collar {root}, part {i}")
            with part.with_suffix(".jsonl").open("rb") as src:
                offset = out.tell()
                shutil.copyfileobj(src, out)
                if out.tell() - offset != length:
                    raise ValueError(f"Incomplete journal for collar {root}, part {i}")
            prunes = part.with_suffix(".cover-prunes")
            if prunes.exists():
                for row in prunes.read_text().splitlines():
                    first, last, earlier, number = map(int, row.split())
                    print(nodes + first, nodes + last, earlier, number, file=log)
            nodes += count
            receipts.append(line)
        size = out.tell()
    tmp = key.with_suffix(".tmp")
    tmp.write_text(f"{nodes} {size} {len(receipts)}\n" + "".join(receipts))
    check_disk_receipt(tmp)
    raw_tmp.replace(journal)
    log_tmp.replace(proof)
    tmp.replace(key.with_suffix(".done"))
    key.with_suffix(".cursor").unlink(missing_ok=True)
    shutil.rmtree(folder)


def grow(work, roots, workers, progress):
    """Give whole collars priority. Ask for subdivisions only when workers are free."""
    pending = deque()
    starts, remaining, live = {}, {}, {}
    binary = str(work / "disks")
    interval = str(SHARE_INTERVAL if workers > 1 else 0)
    for root in roots:
        plan = work / "parts" / str(root) / "plan.json"
        if not plan.exists():
            pending.append((root, None, (), ()))
            continue
        starts[root] = [
            () if s == "-" else tuple(map(int, s.split())) for s in json.loads(plan.read_text())
        ]
        remaining[root] = 0
        for i, low, high in endpoints(starts[root]):
            if not (plan.parent / f"{i}.done").exists():
                pending.append((root, i, low, high))
                remaining[root] += 1
        if not remaining[root]:
            finish_parts(work, root, starts.pop(root))
    try:
        while pending or live:
            if progress.stop():
                break
            while pending and len(live) < workers:
                job = pending.popleft()
                root, part, low, high = job
                args = [binary, str(root), interval]
                key = work / "coverage" / str(root)
                if part is not None:
                    key = work / "parts" / str(root) / str(part)
                    args.extend([str(part), path_text(low), path_text(high)])
                request = key.with_suffix(".share")
                if not live and len(pending) + 1 < workers:
                    request.touch()
                else:
                    request.unlink(missing_ok=True)
                live[job] = key, subprocess.Popen(args, cwd=work)
            spare = workers - len(live)
            for job, (key, proc) in list(live.items()):
                root, part, _, _ = job
                if proc.poll() is None:
                    if spare > 0:
                        request = key.with_suffix(".share")
                        if not request.exists():
                            request.touch()
                        spare -= 1
                    continue
                del live[job]
                key.with_suffix(".share").unlink(missing_ok=True)
                if proc.returncode == OFFERED:
                    slots = max(0, workers - len(live) - len(pending) - 1)
                    jobs = subdivide(work, *job, key, starts, slots)
                    remaining[root] = remaining.get(root, 1) + len(jobs) - 1
                    pending.extend(jobs)
                elif proc.returncode:
                    raise RuntimeError(f"Disk worker {key} exited with {proc.returncode}")
                elif key.with_suffix(".done").exists():
                    if part is not None:
                        remaining[root] -= 1
                        if not remaining[root]:
                            finish_parts(work, root, starts.pop(root))
                elif not progress.stop():
                    raise RuntimeError(f"Disk worker {key} returned without a receipt")
            progress.report("disk growth")
            if live and not (pending and len(live) < workers):
                time.sleep(0.01)
    finally:
        for key, proc in live.values():
            if proc.poll() is None:
                proc.terminate()
        for key, proc in live.values():
            if proc.wait() not in (0, OFFERED, -signal.SIGTERM, -signal.SIGINT):
                raise RuntimeError(f"Disk worker {key} failed during shutdown")
            key.with_suffix(".share").unlink(missing_ok=True)


def completed(work, retained):
    """Check the exact root set and journal lengths, including empty roots."""
    done = set()
    for path in (work / "coverage").glob("*.done"):
        root = int(path.stem)
        if root not in retained or root in done or path.name != f"{root}.done":
            raise ValueError(f"Unexpected completion receipt {path}")
        _, length = check_disk_receipt(path)
        journal = work / "raw" / f"{root}.jsonl"
        if journal.stat().st_size != length:
            raise ValueError(f"Incomplete journal for collar {root}")
        done.add(root)
    return done


def export(work, data, done, workers, progress):
    path = work / "candidates.jsonl"
    temp = path.with_suffix(".tmp")
    count = 0
    sha = hashlib.sha256()
    stream = unique_rows(work, done, workers)
    jobs = ((data["n"], set(data["sizes"]), batch) for batch in batches(stream, 1024))
    with temp.open("wb") as fp:
        for length, block in ordered_pool(encode_batch, jobs, workers):
            fp.write(block)
            sha.update(block)
            count += length
            progress.report("export", candidates=count)
    temp.replace(path)
    return count, sha.hexdigest()


def unique_rows(work, done, workers):
    """Sort canonical JSON byte strings. Equal codes get the least enumerated collar."""
    if not done:
        return
    env = dict(os.environ, LC_ALL="C")
    command = ["sort", "-T", "."]
    if (
        sys.platform.startswith("linux")
        and "GNU" in subprocess.run(["sort", "--version"], capture_output=True, text=True).stdout
    ):
        command += [f"--parallel={workers}", "-S", "1G"]
    command += [f"raw/{i}.jsonl" for i in sorted(done)]
    previous = owner = None
    with subprocess.Popen(command, env=env, cwd=work, stdout=subprocess.PIPE) as proc:
        for row in proc.stdout:
            if not row.endswith(b"\n"):
                raise ValueError("Unterminated journal row")
            code, root = row.rsplit(b"\t", 1)
            root = int(root)
            if root not in done:
                raise ValueError("Unexpected journal owner")
            if code == previous:
                owner = min(root, owner)
            else:
                if previous is not None:
                    yield previous, owner
                previous, owner = code, root
        if proc.wait():
            raise RuntimeError(f"External sort exited with {proc.returncode}")
        if previous is not None:
            yield previous, owner


def encode_batch(job):
    n, allowed_sizes, rows = job
    result = []
    for code, root in rows:
        faces = json.loads(code)
        origin = dict(source="marked face disk census", marked_face=n, collar=root)
        row = record(faces, origin)
        counts = set(map(int, row["face_counts"]))
        if (
            n not in counts
            or counts - allowed_sizes
            or row["vertex_count"] - row["edge_count"] + len(faces) != 2
        ):
            raise ValueError("Closed output violates domain or Euler identity")
        result.append(json.dumps(row, separators=(",", ":")) + "\n")
    return len(rows), "".join(result).encode()


# Worker queues and progress journals


def ignore_interrupt():
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def batches(seq, size):
    it = iter(seq)
    while items := list(islice(it, size)):
        yield items


def ordered_pool(function, jobs, workers):
    """Deterministic streaming order, bounded input and result queues."""
    if workers <= 1:
        yield from map(function, jobs)
        return
    # Spawn prevents inheriting the run lock and open output streams.
    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(workers, mp_context=ctx, initializer=ignore_interrupt) as pool:
        pending = deque()
        for job in jobs:
            pending.append(pool.submit(function, job))
            if len(pending) >= workers * 3:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


class Progress:
    def __init__(self, work, data, seconds):
        self.work = work
        self.start = time.monotonic()
        self.seconds = seconds
        self.stopping = False
        self.last = 0.0
        self.common = dict(
            marked_face=data["n"],
            pass_number=data["n"],
            face_sizes=data["sizes"],
            collars=len(data["cycles"]),
            vertex_bound=data["vertex_bound"],
        )

    def interrupt(self, *_):
        self.stopping = True

    def stop(self):
        return self.stopping or (
            self.seconds > 0 and time.monotonic() - self.start >= self.seconds
        )

    def report(self, stage, force=False, **extra):
        now = time.monotonic()
        if not force and now - self.last < 10:
            return
        self.last = now
        tested = sum(
            min(GATE_CHUNK, self.common["collars"] - int(path.stem))
            for path in (self.work / "gates").glob("*.json")
        )
        done = sum(1 for _ in (self.work / "coverage").glob("*.done"))
        info = dict(
            self.common,
            stage=stage,
            enumeration_exhausted=False,
            tested_collars=tested,
            disk_exhausted_collars=done,
            wall_seconds=round(now - self.start, 2),
            **extra,
        )
        save(self.work / "status.json", info)
        print(json.dumps(info), flush=True)


# Three independent necessary conditions for closing a collar


def check_collar(words, *, branch_limit=128, gram_rounds=3, quadrant_bins=8):
    """Inspect one cyclic list of complete marked-face stars, retaining undecided cases."""
    words = tuple(map(tuple, words))
    n = len(words)
    if (
        n < 3
        or any(
            not 3 <= len(w) <= 5
            or w[0] != n
            or any(type(k) is not int or k not in SIDE for k in w)
            for w in words
        )
        or any(w[-1] != words[(i + 1) % n][1] for i, w in enumerate(words))
    ):
        return {"excluded": False, "reason": "unsupported_collar", "certificate": None}
    if quadrant_bins and not closed_walk_possible(words, quadrant_bins):
        certificate = {"test": "collar_phase_bins_v1", "quadrant_bins": quadrant_bins}
        return {"excluded": True, "reason": "no_closed_phase_walk", "certificate": certificate}
    if any(len(w) == 3 for w in words):
        both = (words, tuple((w[0], *w[:0:-1]) for w in words[::-1]))
        for orientation, oriented in enumerate(both):
            for i, w in enumerate(oriented):
                if len(w) != 3:
                    continue
                steps = trace(oriented, i, branch_limit)
                if steps is not None:
                    certificate = {
                        "test": "anchored_collar_v1",
                        "reverse": bool(orientation),
                        "anchor": i,
                        "steps": steps,
                        "branch_limit": branch_limit,
                    }
                    return {
                        "excluded": True,
                        "reason": "no_fold_branch",
                        "certificate": certificate,
                    }
    if gram_rounds:
        gram = check_arcs(collar_arcs(words), gram_rounds)
        if gram["excluded"]:
            certificate = dict(
                test="collar_gram_v1", rounds=gram["rounds"], reason=gram["reason"]
            )
            return {"excluded": True, "reason": gram["reason"], "certificate": certificate}
    return {"excluded": False, "reason": "undecided", "certificate": None}


def replay_collar(words, certificate):
    """Check the recorded contradiction without searching for alternative certificates."""
    words = tuple(map(tuple, words))
    if certificate.get("test") == "collar_phase_bins_v1":
        return not closed_walk_possible(words, certificate["quadrant_bins"])
    if certificate.get("test") == "anchored_collar_v1":
        if certificate["reverse"]:
            words = tuple((w[0], *w[:0:-1]) for w in words[::-1])
        steps = trace(words, certificate["anchor"], certificate["branch_limit"])
        return steps is not None and steps == certificate["steps"]
    if certificate.get("test") == "collar_gram_v1":
        result = check_arcs(collar_arcs(words), certificate["rounds"])
        return result["excluded"] and result["reason"] == certificate["reason"]
    return False


# Phase test. Enclose the circle in arcs. Every possible incoming phase
# must have a path back to its own arc after one circuit.


def closed_walk_possible(words, m):
    # Testing a rare trivalent constraint first often discards a bin at once.
    root = min(range(len(words)), key=lambda i: len(words[i]))
    ordered = words[root:] + words[:root]
    for i, active in enumerate(phase_transitions(ordered[0], m)):
        for word in ordered[1:]:
            if not active:
                break
            active = advance(word, m, active)
        if active & (1 << i):
            return True
    return False


@lru_cache(maxsize=65536)
def advance(word, m, active):
    rows = phase_transitions(word, m)
    following = 0
    while active:
        bit = active & -active
        following |= rows[bit.bit_length() - 1]
        active ^= bit
    return following


@lru_cache(maxsize=8192)
def phase_transitions(word, m):
    """Row i encloses the possible outgoing phase bins for incoming bin i."""
    bins = phase_bins(m)
    n, p, q = word[0], word[1], word[-1]
    interior, s = trig(n)
    c = neg(interior)
    cp, sp = trig(p)
    cq, sq = trig(q)
    targets = [(mul(sq, y), mul(sq, w)) for y, w in bins]
    if len(word) == 4:
        allowed_dot = cosine(word[2])
    elif len(word) == 5:
        cr, sr = trig(word[2])
        cs, ss = trig(word[3])
        centre, radius = mul(cr, cs), mul(sr, ss)
        allowed_dot = (centre[0] - radius[1], centre[1] + radius[1])
    masks = []
    for x, z in bins:
        u, v, h = incoming_ray(c, s, cp, sp, x, z)
        mask = 0
        if len(word) == 3:
            if overlaps(u, cq):
                for j, (y, w) in enumerate(targets):
                    if overlaps(v, y) and overlaps(h, w):
                        mask |= 1 << j
        else:
            first = mul(u, cq)
            for j, (y, w) in enumerate(targets):
                dot = add(first, add(mul(v, y), mul(h, w)))
                if overlaps(dot, allowed_dot):
                    mask |= 1 << j
        masks.append(mask)
    return tuple(masks)


@lru_cache(maxsize=8)
def phase_bins(m):
    """Exactly enclose four rotations of the rational arc t=tan(phi/2), 0 <= t <= 1."""
    if not 1 <= m <= 128:
        raise ValueError("quadrant_bins must be between 1 and 128")
    bins = []
    for lo in range(m):
        hi = lo + 1
        dl, dh = m * m + lo * lo, m * m + hi * hi
        x = enclosing_rationals(m * m - hi * hi, dh, m * m - lo * lo, dl)
        z = enclosing_rationals(2 * m * lo, dl, 2 * m * hi, dh)
        for _ in range(4):
            bins.append((x, z))
            x, z = neg(z), x
    return tuple(bins)


def incoming_ray(c, s, cp, sp, x, z):
    """Resolve the incoming side ray along, across and above the next base edge."""
    spx = mul(sp, x)
    return neg(add(mul(spx, s), mul(cp, c))), sub(mul(spx, c), mul(cp, s)), mul(sp, z)


def enclosing_rationals(low_num, low_den, high_num, high_den):
    return low_num * S // low_den, -(-high_num * S // high_den)


# Anchored folds. A trivalent vertex fixes the first phase up to reflection.


class Indeterminate(Exception):
    """An interval division or branch bound prevents a geometric conclusion."""


def trace(words, anchor, branch_limit):
    """Return the step where every branch failed, or None if undecided."""
    n = len(words)
    try:
        try:
            start = initial(*words[anchor])
        except Impossible:
            return 0
        states = {start}
        for depth in range(n):
            w = words[(anchor + depth) % n]
            if len(w) > 4:
                return None
            following = set()
            for state in states:
                for x, z in fold_step(w, state):
                    if not overlaps(x, FULL) or not overlaps(z, FULL):
                        continue
                    x, z = meet(x, FULL), meet(z, FULL)
                    if depth + 1 == n and (
                        not overlaps(x, start[0]) or not overlaps(z, start[1])
                    ):
                        continue
                    following.add((x, z))
                    if len(following) > branch_limit:
                        return None
            if not following:
                return depth + 1
            states = following
    except Indeterminate:
        return None
    return None


@lru_cache(maxsize=8192)
def initial(n, p, q):
    c, s = trig(n)
    cp, sp = trig(p)
    cq, _ = trig(q)
    # trig(n) is the interior angle. The turn between base tangents is its supplement.
    x = divide(neg(add(cq, mul(cp, neg(c)))), mul(sp, s))
    x = meet(x, FULL)
    return x, sqrt(sub(ONE, square(x)))


@lru_cache(maxsize=65536)
def fold_step(word, state):
    n, p, q = word[0], word[1], word[-1]
    interior, s = trig(n)
    c = neg(interior)
    cp, sp = trig(p)
    cq, sq = trig(q)
    longitudinal, transverse, height = incoming_ray(c, s, cp, sp, *state)
    if len(word) == 3:
        if not overlaps(longitudinal, cq):
            return ()
        return ((divide(transverse, sq), divide(height, sq)),)
    a, b = mul(sq, transverse), mul(sq, height)
    d = sub(cosine(word[2]), mul(cq, longitudinal))
    norm = add(square(a), square(b))
    disc = sub(norm, square(d))
    if disc[1] < 0:
        return ()
    radius = divide(sqrt(disc), norm)
    mid_x, mid_z = divide(mul(d, a), norm), divide(mul(d, b), norm)
    dx, dz = mul(b, radius), mul(a, radius)
    return ((sub(mid_x, dx), add(mid_z, dz)), (add(mid_x, dx), sub(mid_z, dz)))


# Gram test. Adjacent links impose equalities on pairs of unit rays.


def collar_arcs(words):
    # Give every off-base ray its own unused endpoint at each base vertex.
    # Forgetting identifications away from the base only relaxes the constraints.
    arcs = {}
    n = len(words)
    fresh = n
    for i, w in enumerate(words):
        extra = len(w) - 2
        rays = [(i - 1) % n, *range(fresh, fresh + extra), (i + 1) % n]
        fresh += extra
        arcs[i] = [(rays[-1], rays[0], n)]
        arcs[i].extend(zip(rays[:-1], rays[1:], w[1:], strict=True))
    return arcs


def check_arcs(corners, max_rounds):
    """Bound dot products of unit rays at each marked vertex.

    Across an edge vu the dot product of the neighboring rays is the same at
    v and u. Union-find represents that equality. A negative minor or nonzero
    4x4 determinant rules out a three-dimensional Gram matrix. The iteration
    limit only weakens the test.
    """
    rounds = 0

    def finish(excluded, reason):
        return dict(excluded=excluded, reason=reason, rounds=rounds)

    parent = {}
    pins = []
    matrices = []

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        a, b = find(a), find(b)
        if a != b:
            parent[b] = a

    for v, arcs in corners.items():
        neighbors = sorted({u for a, b, n in arcs for u in (a, b)})
        keys = {
            tuple(sorted((a, b))): ("pair", v, min(a, b), max(a, b))
            for a, b in combinations(neighbors, 2)
        }
        for key in keys.values():
            find(key)
        incoming = {b: a for a, b, n in arcs}
        outgoing = {a: b for a, b, n in arcs}
        for a, b, n in arcs:
            pins.append((keys[tuple(sorted((a, b)))], cosine(n)))
        for u in incoming.keys() & outgoing.keys():
            pair = tuple(sorted((incoming[u], outgoing[u])))
            union(keys[pair], ("edge", min(v, u), max(v, u)))
        matrices.append((neighbors, keys))
    domains = {find(k): FULL for k in parent}
    try:
        for key, value in pins:
            root = find(key)
            domains[root] = meet(domains[root], value)
        triples = []
        quads = []
        for neighbors, keys in matrices:

            def key(a, b, keys=keys):
                return find(keys[tuple(sorted((a, b)))])

            triples.extend(
                (key(a, b), key(a, c), key(b, c)) for a, b, c in combinations(neighbors, 3)
            )
            quads.extend(
                (key(a, b), key(a, c), key(a, d), key(b, c), key(b, d), key(c, d))
                for a, b, c, d in combinations(neighbors, 4)
            )
        # Identical local constraints need only be visited once per round.
        triples = list(dict.fromkeys(triples))
        quads = list(dict.fromkeys(quads))
        changed = True
        while changed and rounds < max_rounds:
            rounds += 1
            changed = False
            for keys in triples:
                a, b, c = (domains[k] for k in keys)
                if keys[0] != keys[1] and keys[0] != keys[2] and keys[1] != keys[2]:
                    narrowed, reason = contract3(a, b, c)
                    if reason:
                        return finish(True, reason)
                    if narrowed != (a, b, c):
                        changed = True
                        domains.update(zip(keys, narrowed, strict=True))
                    continue
                if det3(a, b, c)[1] < 0:
                    return finish(True, "negative_3x3_Gram_minor")
                for i in range(3):
                    z = keys[i]
                    x, y = (domains[keys[j]] for j in range(3) if j != i)
                    new = gram_bound(domains[z], x, y)
                    if new != domains[z]:
                        changed = True
                        domains[z] = new
            for keys in quads:
                lo, hi = det4(*(domains[k] for k in keys))
                if lo > 0 or hi < 0:
                    return finish(True, "nonzero_4x4_Gram_determinant")
    except Impossible:
        return finish(True, "inconsistent_Gram_bounds")
    return finish(False, "round_limit" if changed else "unresolved")


@lru_cache(maxsize=65536)
def contract3(a, b, c):
    """Contract three distinct dot products. Repeated variables need immediate updates."""
    if det3(a, b, c)[1] < 0:
        return None, "negative_3x3_Gram_minor"
    values = [a, b, c]
    try:
        for i, j, k in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
            x, y = values[j], values[k]
            values[i] = gram_bound(values[i], x, y)
    except Impossible:
        return None, "inconsistent_Gram_bounds"
    return tuple(values), None


def gram_bound(z, x, y):
    """The 3-by-3 minor implies |z - xy| <= sqrt((1-x²)(1-y²))."""
    radius = sqrt(mul(meet(sub(ONE, square(x)), (0, S)), meet(sub(ONE, square(y)), (0, S))))
    centre = mul(x, y)
    return meet(z, (centre[0] - radius[1], centre[1] + radius[1]))


def det3(a, b, c):
    return sub(add(ONE, scale(mul(mul(a, b), c), 2)), add(add(square(a), square(b)), square(c)))


@lru_cache(maxsize=32768)
def det4(a, b, c, d, e, f):
    # Off-diagonal entries 01, 02, 03, 12, 13, 23. Every diagonal entry is one.
    result = ONE
    for x in (a, b, c, d, e, f):
        result = sub(result, square(x))
    for x, y, z in ((a, b, d), (a, c, e), (b, c, f), (d, e, f)):
        result = add(result, scale(mul(mul(x, y), z), 2))
    for x, y in ((a, f), (b, e), (c, d)):
        result = add(result, mul(square(x), square(y)))
    for x, y, z, t in ((a, b, e, f), (a, c, d, f), (b, c, d, e)):
        result = sub(result, scale(mul(mul(x, y), mul(z, t)), 2))
    return result


# Integer interval arithmetic and the interior angles of regular faces

S = 1 << 52
FULL = (-S, S)
ONE = (S, S)
ZERO = (0, 0)


class Impossible(Exception):
    """The interval is empty, so the corresponding constraints are inconsistent."""


def add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def neg(x):
    return (-x[1], -x[0])


def sub(x, y):
    return add(x, neg(y))


def mul(x, y):
    q = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(q) // S, -(-max(q) // S)


def scale(x, n):
    return (x[0] * n, x[1] * n) if n >= 0 else (x[1] * n, x[0] * n)


def div_int(x, n):
    return x[0] // n, -(-x[1] // n)


def square(x):
    lo = 0 if x[0] <= 0 <= x[1] else min(x[0] * x[0], x[1] * x[1])
    hi = max(x[0] * x[0], x[1] * x[1])
    return lo // S, -(-hi // S)


def sqrt(x):
    if x[1] < 0:
        raise Impossible
    lo = isqrt(max(0, x[0]) * S)
    hi = isqrt(x[1] * S)
    return lo, hi + (hi * hi < x[1] * S)


def meet(x, y):
    r = (max(x[0], y[0]), min(x[1], y[1]))
    if r[0] > r[1]:
        raise Impossible
    return r


def divide(a, b):
    if b[0] <= 0:
        raise Indeterminate
    fractions = [(x * S, y) for x in a for y in b]
    return min(x // y for x, y in fractions), max(-(-x // y) for x, y in fractions)


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


R2 = sqrt((2 * S, 2 * S))
R5 = sqrt((5 * S, 5 * S))
SIDE = {
    3: (S // 2, S // 2),
    4: ZERO,
    5: div_int(sub(ONE, R5), 4),
    6: (-S // 2, -S // 2),
    8: neg(div_int(R2, 2)),
    10: neg(div_int(add(ONE, R5), 4)),
}


# These six face sizes exhaust the disk passes, including maxima 8 and 10.
def cosine(n):
    return SIDE[n]


@lru_cache(maxsize=128)
def trig(n):
    c = cosine(n)
    return c, sqrt(sub(ONE, square(c)))
