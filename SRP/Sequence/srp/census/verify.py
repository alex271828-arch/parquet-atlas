"""Independently check topology, canonical labelling, and proof coverage.

This tests the records and summary. Coverage of excluded branches remains a
separate claim of the enumerator and its mathematical proof.
"""

import json
import sqlite3
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from fractions import Fraction
from hashlib import sha256
from math import lcm

from .combinatorics import ODD, canonical_faces, sizes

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
                for v in face[j + 2 : len(face) - (j == 0)]:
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
    if (
        remainder
        or nv < 4
        or any(
            type(row[key]) is not int or row[key] != size
            for key, size in (
                ("vertex_count", nv),
                ("edge_count", ne),
                ("face_count", len(faces)),
            )
        )
    ):
        raise ValueError("invalid sphere counts")
    if row["face_counts"] != {str(k): m for k, m in counts.items()} or any(
        type(k) is not int for k in row["face_counts"].values()
    ):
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
    summary = json.loads((work / "summary.json").read_bytes(), object_pairs_hook=unique_fields)
    if not isinstance(summary, dict) or summary.get("enumeration_exhausted") is not True:
        raise ValueError("missing or incomplete enumeration")
    passes = [summary[k] for k in ("marked_face", "n", "pass_number") if k in summary]
    if not passes or any(type(p) is not int or p != n for p in passes):
        raise ValueError("wrong pass")
    count = summary["candidates"]
    if (
        type(count) is not int
        or count < 1
        or summary.get("open_collars", 0) != 0
        or summary.get("exhausted_collars") != summary.get("collars")
        or any(summary.get(k, count) != count for k in ("count", "candidate_count"))
    ):
        raise ValueError("inconsistent enumeration summary")
    digest = sha256()
    seen = set()
    path = work / "candidates.jsonl"
    workers = min(workers, 1 + path.stat().st_size // BLOCK)
    with path.open("rb") as stream:
        for ids in blocks(stream, digest, n, workers, deep):
            for key in ids:
                if key in seen:
                    raise ValueError(f"duplicate candidate at row {len(seen) + 1} ({key.hex()})")
                seen.add(key)
    if len(seen) != count:
        raise ValueError("candidate count differs from enumeration summary")
    if summary.get("catalogue_sha256", digest.hexdigest()) != digest.hexdigest():
        raise ValueError("catalogue hash differs from summary")
    return dict(
        pass_number=n,
        candidates=count,
        catalogue_sha256=digest.hexdigest(),
        enumeration_exhausted=True,
        topology=True,
        unique_ids=True,
        independent_topology_and_canonicalization=deep,
    )


def bound(path, fingerprint):
    content = path.read_bytes()
    if sha256(content).hexdigest() != fingerprint:
        raise ValueError(f"Evidence digest mismatch at {path}")
    return json.loads(content)


def check_cover(folder, n, binding, source):
    path = folder / "proof" / f"n{n}" / "result.json"
    if str(path.relative_to(folder)) != binding["proof_report"]:
        raise ValueError("Proof reported from a different pass")
    proof = bound(path, binding["proof_report_sha256"])
    if (
        proof["plan"]["n"] != n
        or proof["source_sha256"] != source
        or proof["status"] != "exhausted-provisional"
        or proof["count"] != len(proof["bodies"])
        or set(proof["plan"]["intervals"]) != set(proof["coverage"])
        or not proof["coverage"]
        or any(row.get("open") for row in proof["finite"].values())
    ):
        raise ValueError(f"Incomplete proof at mark {n}")
    # Trace the binary subdivision tree from the exact initial partition.
    # An interval recorded as possible must be split or explicitly re-marked.
    db = sqlite3.connect(path.with_name("coverage.sqlite").as_uri() + "?mode=ro", uri=True)
    try:
        if db.execute("SELECT id,n FROM binding").fetchall() != [(source, n)]:
            raise ValueError("Interval database belongs to a different computation")
        rows = {(c, i, d): p for c, i, d, p in db.execute("SELECT c,i,d,possible FROM boxes")}
    finally:
        db.close()
    count = len(rows)
    residual = 0
    for case, stats in proof["coverage"].items():
        first = stats["first_depth"]
        if first not in (8, 11):
            raise ValueError("Invalid initial subdivision")
        pending = [(i, first) for i in range(1 << first)]
        unresolved = set(map(tuple, stats["open"]))
        if unresolved and (n != 7 or case.startswith("tri-") or proof["re_marking"]["open"]):
            raise ValueError(f"Unresolved intervals in {case}")
        leaves = maximum = 0
        mass = Fraction(0)
        while pending:
            i, d = pending.pop()
            verdict = rows.pop((case, i, d), None)
            if verdict == 0:
                leaves += 1
                maximum = max(maximum, d)
                mass += Fraction(1, 1 << d)
            elif verdict == 1:
                if (i, d) in unresolved:
                    unresolved.remove((i, d))
                    residual += 1
                else:
                    pending.extend(((2 * i, d + 1), (2 * i + 1, d + 1)))
            else:
                raise ValueError(f"Invalid or missing interval {case}, {i}, {d}")
        if (
            unresolved
            or leaves != stats["leaves"]
            or maximum != stats["depth"]
            or mass != Fraction(stats["mass"])
        ):
            raise ValueError(f"Cover disagrees with the reported measures in {case}")
    if rows or (residual and proof["re_marking"]["counts"]["phase_boxes"] != residual):
        raise ValueError("Unaccounted dyadic intervals")
    if count != binding.get("dyadic_intervals_recorded", count):
        raise ValueError("Inconsistent number of dyadic intervals")
    return proof


def check_odd(folder, n, info):
    cfg = json.loads((folder / "marked-configuration.json").read_bytes())
    proof = check_cover(folder, n, info, cfg["proof_source_sha256"])
    published = [
        json.loads(line)["faces"]
        for line in (folder / "candidates.jsonl").read_bytes().splitlines()
    ]
    if [canonical_faces(item["faces"]) for item in proof["bodies"]] != [
        tuple(map(tuple, faces)) for faces in published
    ]:
        raise ValueError("The odd-pass constructions and export disagree")


def check_ambient(folder, info):
    if info["excluded_sizes"] != {"8": [7], "10": [7, 9]}:
        raise ValueError("Incorrect odd-face exclusions for even passes")
    menus = {}
    for n in (8, 10):
        row = info["domains"][str(n)]
        domain = bound(folder / f"link-domain-{n}.json", row["sha256"])
        menus[n] = set(map(tuple, domain["retained"]))
        if domain["allowed_face_sizes"] != list(range(3, n + 1)):
            raise ValueError("The auxiliary proof must use the entire ambient domain")
    if not menus[8] <= menus[10]:
        raise ValueError("The larger domain does not cover all vertex words of the smaller one")
    for n in (7, 9):
        regular = folder.parent / f"pass-{n:02d}"
        binding = info["inputs"][str(n)]
        primary = bound(
            regular / "proof" / f"n{n}" / "result.json", binding["proof_report_sha256"]
        )
        if (
            sha256((regular / "candidates.jsonl").read_bytes()).hexdigest()
            != binding["catalogue_sha256"]
        ):
            raise ValueError(f"Changed input to the auxiliary proof for mark {n}")
        enlarged = check_cover(folder, n, info["proofs"][str(n)], info["proof_source_sha256"])
        if primary["bodies"] != enlarged["bodies"] or any(
            max(map(len, b["faces"])) != n for b in enlarged["bodies"]
        ):
            raise ValueError(f"Unresolved mixed construction at mark {n}")


def check_words(n, domain):
    words = domain["retained"] if n in ODD else domain["links"]
    menu = sizes(n)
    actual = domain["allowed_face_sizes"] if n in ODD else domain["sizes"]
    if list(actual) != menu or not words or not any(n in w for w in words):
        raise ValueError(f"Pass {n}: missing or incorrect vertex alphabet")
    if any(len(w) not in (3, 4, 5) or any(k not in menu for k in w) for w in words):
        raise ValueError(f"Pass {n}: prohibited face in a vertex word")
    return len(words)


def check_disk_receipt(path):
    """Check the whole-root totals and the ordered half-open DFS ranges, if split."""
    header, *parts = path.read_text().splitlines()
    nodes, length, *count = map(int, header.split())
    if nodes < 1 or length < 0 or count != ([len(parts)] if parts else []) or len(parts) == 1:
        raise ValueError(f"Incomplete disk receipt {path}")
    if parts:
        start = ()
        visited = size = 0
        for i, row in enumerate(parts):
            totals, low, high = row.split("\t")
            n, m = map(int, totals.split())
            a = () if low == "-" else tuple(map(int, low.split()))
            b = () if high == "-" else tuple(map(int, high.split()))
            if (
                n < 0
                or m < 0
                or not low.strip()
                or not high.strip()
                or a != start
                or any(j < 0 for j in b)
                or (b and b <= a)
                or (not b) != (i == len(parts) - 1)
            ):
                raise ValueError(f"Invalid disk partition {path}")
            start = b
            visited += n
            size += m
        if (visited, size) != (nodes, length):
            raise ValueError(f"Inconsistent disk totals {path}")
    return nodes, length


def check_roots(folder, domain, info):
    """Require a partition of all collars. Equal totals alone do not suffice."""
    total = len(domain["cycles"])
    done = set()
    for path in (folder / "coverage").glob("*.done"):
        check_disk_receipt(path)
        done.add(int(path.stem))
    rejected = set()
    with (folder / "collar-certificates.jsonl").open() as f:
        for line in f:
            row = json.loads(line)
            k = row["root"]
            if k in rejected or row["excluded"] is not True or not row["certificate"]:
                raise ValueError(f"Invalid or duplicate exclusion at collar {k}")
            rejected.add(k)
    if (
        done & rejected
        or done | rejected != set(range(total))
        or info["collars"] != total
        or info["open_collars"] != 0
        or info["disk_exhausted_collars"] != len(done)
        or info["geometry_excluded_collars"] != len(rejected)
    ):
        raise ValueError("Incomplete or inconsistent collar coverage")
