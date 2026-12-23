#!/usr/bin/env python3
"""Audit the candidate export without reading earlier catalogues or solver outputs.

This tests the records and summary. Coverage of excluded branches remains a
separate claim of the enumerator and its mathematical proof.
"""
import argparse
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
import fcntl
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

UNIT = lcm(*range(3, 12))
ANGLE = {k: UNIT - 2 * (UNIT // k) for k in range(3, 12)}
BLOCK = 128 * 1024


def unique_fields(pairs):
    value = dict(pairs)
    if len(value) != len(pairs):
        raise ValueError("duplicate JSON field")
    return value


def canonical(faces, darts, stars):
    """Test minimality in both hands without using the production canonicalizer.

    Each minimal anchor gives a dual breadth-first walk. Stop each comparison
    at its first differing face. The input must be attained by at least one
    walk and beaten by none.
    """
    width = min(map(len, faces))
    if len(faces[0]) != width:
        return False
    signatures = [sorted(len(faces[f]) for f in around) for around in stars]
    anchor = [signatures[v] for v in faces[0]]
    matched = False
    for face_id, face in enumerate(faces):
        if len(face) != width:
            continue
        for j, v in enumerate(face):
            if signatures[v] < anchor[0]:
                return False
            if signatures[v] > anchor[0]:
                continue
            for step in (1, -1):
                start = [signatures[face[(j + k * step) % width]] for k in range(width)]
                if start < anchor:
                    return False
                if start != anchor:
                    continue
                seen = {face_id}
                queue = [(face_id, j)]
                labels = {}
                for idx, (f, pos) in enumerate(queue):
                    ring = faces[f]
                    m = len(ring)
                    cycle = [ring[(pos + step * k) % m] for k in range(m)]
                    encoded = [labels.setdefault(x, len(labels)) for x in cycle]
                    if encoded < faces[idx]:
                        return False
                    if encoded > faces[idx]:
                        break
                    for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                        if step == 1:
                            other, corner = darts[b, a]
                        else:
                            other, k = darts[a, b]
                            corner = (k + 1) % len(faces[other])
                        if other not in seen:
                            seen.add(other)
                            queue.append((other, corner))
                else:
                    matched = True
    return matched


def topology(faces, nv, deep):
    """Check a connected oriented sphere with simple faces and circular links."""
    darts = {}
    stars = [[] for _ in range(nv)]
    for i, face in enumerate(faces):
        if len(set(face)) != len(face):
            raise ValueError("repeated vertex in face")
        for j, v in enumerate(face):
            if type(v) is not int or not 0 <= v < nv:
                raise ValueError("vertex labels must be consecutive integers from zero")
            edge = (v, face[(j + 1) % len(face)])
            if edge in darts:
                raise ValueError("repeated directed edge")
            darts[edge] = (i, j)
            stars[v].append(i)

    # Every vertex pair shared by two faces must be an edge of both. In
    # particular a face diagonal cannot be an edge or any other diagonal.
    diagonals = set()
    dual = [[] for _ in faces]
    for (u, v), (i, _) in darts.items():
        if (v, u) not in darts:
            raise ValueError("missing opposite edge")
        dual[i].append(darts[v, u][0])
    for face in faces:
        if len(face) > 3:
            for j, u in enumerate(face):
                for v in face[j + 2:len(face) - (j == 0)]:
                    key = (u, v) if u < v else (v, u)
                    if key in darts or key in diagonals:
                        raise ValueError("improper face intersection")
                    diagonals.add(key)
    reached = {0}
    queue = [0]
    for f in queue:
        for g in dual[f]:
            if g not in reached:
                reached.add(g)
                queue.append(g)
    if len(reached) != len(faces):
        raise ValueError("disconnected dual graph")

    for v, around in enumerate(stars):
        if not 3 <= len(around) <= 5:
            raise ValueError("invalid vertex degree")
        angles = [ANGLE[len(faces[f])] for f in around]
        if not 2 * max(angles) < sum(angles) < 2 * UNIT:
            raise ValueError("vertex link violates an angle constraint")
        first = around[0]
        f = first
        for k in range(len(around)):
            ring = faces[f]
            f = darts[v, ring[ring.index(v) - 1]][0]
            if f == first:
                break
        if f != first or k + 1 != len(around):
            raise ValueError("disconnected vertex link")
    if deep and not canonical(faces, darts, stars):
        raise ValueError("noncanonical face list")


def record(line, n, deep):
    row = json.loads(line, object_pairs_hook=unique_fields)
    if not isinstance(row, dict) or row.get("schema") != "srp-closed-candidate-v1":
        raise ValueError("invalid candidate schema")
    origin = row["origin"]
    if not isinstance(origin, dict) or origin.get("marked_face", n) != n:
        raise ValueError("invalid pass provenance")
    faces = row["faces"]
    if not isinstance(faces, list) or not faces or not all(isinstance(f, list) for f in faces):
        raise ValueError("expected a list of polygon boundaries")
    counts = Counter(map(len, faces))
    if min(counts) < 3 or max(counts) != n or (n in (8, 10) and (7 in counts or 9 in counts)):
        raise ValueError("face outside the pass alphabet or missing maximum face")
    ne, remainder = divmod(sum(k * m for k, m in counts.items()), 2)
    nv = 2 + ne - len(faces)
    if (remainder or nv < 4 or any(type(row[key]) is not int or row[key] != size for key, size in
                                  (("vertex_count", nv), ("edge_count", ne), ("face_count", len(faces))))):
        raise ValueError("invalid sphere counts")
    if (row["face_counts"] != {str(k): m for k, m in counts.items()}
            or any(type(k) is not int for k in row["face_counts"].values())):
        raise ValueError("face counts disagree with cycles")
    topology(faces, nv, deep)
    key = sha256(repr((-1, tuple(map(tuple, faces)))).encode("ascii"))
    if row["candidate_id"] != key.hexdigest():
        raise ValueError("candidate ID differs from encoded faces")
    return key.digest()


def check_block(lines, first, n, deep):
    ids = []
    for ordinal, line in enumerate(lines, first):
        try:
            ids.append(record(line, n, deep))
        except (ValueError, TypeError, KeyError) as exc:
            raise ValueError(f"candidate row {ordinal}: {exc}") from exc
    return ids


def blocks(stream, digest, n, workers, deep):
    """Hash the exact bytes in serial order, bounding the outstanding batches."""
    first = 1
    with ExitStack() as stack:
        pool = stack.enter_context(ProcessPoolExecutor(workers)) if workers > 1 else None
        pending = deque()
        while lines := stream.readlines(BLOCK):
            digest.update(b"".join(lines))
            if pool:
                pending.append(pool.submit(check_block, lines, first, n, deep))
                if len(pending) >= 2 * workers:
                    yield pending.popleft().result()
            else:
                yield check_block(lines, first, n, deep)
            first += len(lines)
        while pending:
            yield pending.popleft().result()


def audit(work, n, workers=1, deep=False):
    with ExitStack() as stack:
        for name in ("manager.lock", "marked.lock"):
            if (work / name).exists():
                lock = stack.enter_context((work / name).open("rb"))
                fcntl.flock(lock, fcntl.LOCK_SH | fcntl.LOCK_NB)
        summary = json.loads((work / "summary.json").read_bytes(), object_pairs_hook=unique_fields)
        if not isinstance(summary, dict) or summary.get("enumeration_exhausted") is not True:
            raise ValueError("missing or incomplete enumeration")
        passes = [summary[k] for k in ("marked_face", "n", "pass_number") if k in summary]
        if not passes or any(type(p) is not int or p != n for p in passes):
            raise ValueError("wrong pass")
        count = summary["candidates"]
        if (type(count) is not int or count < 1 or summary.get("open_collars", 0) != 0
                or summary.get("exhausted_collars") != summary.get("collars")
                or any(summary.get(k, count) != count for k in ("count", "candidate_count"))):
            raise ValueError("inconsistent enumeration summary")
        digest = sha256()
        seen = set()
        path = work / "candidates.jsonl"
        workers = min(workers, 1 + path.stat().st_size // BLOCK)
        with path.open("rb") as stream:
            for ids in blocks(stream, digest, n, workers, deep):
                for key in ids:
                    if key in seen:
                        raise ValueError(f"duplicate candidate at row {len(seen)+1} ({key.hex()})")
                    seen.add(key)
        if len(seen) != count:
            raise ValueError("candidate count differs from enumeration summary")
        if summary.get("catalogue_sha256", digest.hexdigest()) != digest.hexdigest():
            raise ValueError("catalogue hash differs from summary")
        return dict(pass_number=n, candidates=count, catalogue_sha256=digest.hexdigest(),
                    enumeration_exhausted=True, topology=True, unique_ids=True,
                    independent_topology_and_canonicalization=deep)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=range(3, 12))
    parser.add_argument("--output", required=True, type=Path, help="pass work directory")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--deep", action="store_true", help="also recompute canonicality under relabeling and reflection")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    try:
        print(json.dumps(audit(args.output, args.n, args.workers, args.deep), indent=2))
    except (ValueError, OSError, TypeError, KeyError) as exc:
        parser.exit(1, f"Audit failed: {exc}\n")


if __name__ == "__main__":
    main()
