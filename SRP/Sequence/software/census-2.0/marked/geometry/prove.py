"""Plan or compute an exhaustive marked-face census, with source-bound resumption."""

import hashlib
import json
import os
import sqlite3
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path

from flint import arb
import flint

from caps import cap_possible, deep_cap_possible, links, pi, set_links
from collars import Fold, TriangularRim

ROOT = Path(__file__).resolve().parent
SIZES = (7, 9, 11)


def configure(menu):
    """Initialize the driver and each forked or spawned interval worker."""
    set_links(menu)
    engine.cache_clear()


def plan(n):
    if n not in SIZES or not links:
        raise ValueError("expected a supported odd mark and generated link menu")
    marked = sorted(w for w in links if n in w)
    squares = {(4, 4, n), (3, 3, 4, n), (3, 4, 3, n), (3, 3, 3, n)}
    pentagons = {(5, 5, n), (3, 3, 5, n), (3, 5, 3, n)}
    if set(marked) == squares:
        mixed = "square folds"
    elif set(marked) == squares | pentagons:
        mixed = "square and pentagon folds"
    else:
        raise ValueError(f"unsupported marked-link alphabet for {n}: {marked}")
    sizes = sorted({v for w in marked for v in w if v not in (n, 3)})
    cases = ["tri-TP"]
    if (n - 2) * 180 < n * 150 - 30:
        cases.append("tri-TQ")
    cases += [
        f"{kind}-{v}" for kind in ("corner", "edge") for v in sizes
    ]
    return dict(n=n, marked_links=marked, square_cap="odd parity",
                triangular_cap="phase cover", mixed=mixed,
                finite_adjacent_squares=True, intervals=cases)


def face_lists(n, augmented):
    bottom = list(range(n))
    top = list(range(n, 2 * n))
    bases = [bottom[::-1], top]
    squares = []
    triangles = []
    for i in range(n):
        j = (i + 1) % n
        squares.append([i, j, n + j, n + i])
        triangles.extend(([i, j, n + i], [n + i, j, n + j]))
    yield dict(name="antiprism", faces=bases + triangles)
    for k in range(n // 2 + 1 if augmented else 1):
        for chosen in combinations(range(n), k):
            if any((i + 1) % n in chosen for i in chosen):
                continue
            canonical = min(
                tuple(sorted((sign * i + b) % n for i in chosen))
                for sign in (-1, 1)
                for b in range(n)
            )
            if chosen != canonical:
                continue
            faces = bases.copy()
            apex = 2 * n
            for i, side in enumerate(squares):
                if i not in chosen:
                    faces.append(side)
                    continue
                faces.extend([a, b, apex] for a, b in zip(side, side[1:] + side[:1]))
                apex += 1
            yield dict(
                name="augmented prism" if k else "prism",
                augmented_sides=chosen,
                faces=faces,
            )


@lru_cache(None)
def engine(n, case):
    if case.startswith("tri-"):
        return TriangularRim(n, 4 if case == "tri-TQ" else 5)
    return Fold(n)


def test_box(task):
    n, case, i, d = task
    solver = engine(n, case)
    phase = pi * arb(2 * i + 1, 1) / 2 ** (d + 1)
    stage = "local window"
    try:
        if case.startswith("tri-"):
            remaining = solver.unresolved(2 * phase)
            # Closing the entire rim enumerates two half walks. Its cost
            # grows with n, so first give the short window more refinements.
            if remaining and n % 2 and d >= 2 * (n - 1):
                stage = "full rim"
                remaining = solver.full_ring_possible(2 * phase)
        else:
            stage = "joined collar"
            test = cap_possible
            if d >= 24:
                stage = "next cap layer"
                test = deep_cap_possible
            remaining = solver.possible(case, phase, test)
    except (ArithmeticError, ValueError) as error:
        remaining = True
        stage = f"inconclusive: {error}"
    return case, i, d, bool(remaining), stage


def source_id(menu):
    """Bind the interval database to this code and the actual cap alphabet."""
    digest = hashlib.sha256(f"{flint.__version__}/{flint.__FLINT_VERSION__}".encode())
    for path in sorted(ROOT.glob("*.py")) + [ROOT.parent / "domain.py"]:
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    digest.update(json.dumps(menu, separators=(",", ":")).encode())
    return digest.hexdigest()


def save(path, data):
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(data, indent=2) + "\n")
    os.replace(tmp, path)


def cover(n, cases, db, workers, limit):
    # A terminal exclusion is inherited by every subinterval. A possible
    # parent never counts towards the measure excluded.
    db.execute(
        "CREATE TABLE IF NOT EXISTS boxes (c TEXT,i INTEGER,d INTEGER,possible INTEGER,stage TEXT,PRIMARY KEY(c,i,d))"
    )
    known = {
        (c, i, d): possible
        for c, i, d, possible in db.execute("SELECT c,i,d,possible FROM boxes")
    }
    # Wide windows on the 11-gon produce very uneven fold trees. Assign
    # narrower disjoint interiors up front, still including both endpoints.
    first = min(limit, 11 if n == 11 else 8)
    stats = {c: dict(mass=Fraction(), leaves=0, depth=0, first_depth=first, open=[]) for c in cases}
    frontier = [(c, i, first) for c in cases for i in range(1 << first)]

    def account(c, i, d, possible):
        item = stats[c]
        if not possible:
            item["mass"] += Fraction(1, 2**d)
            item["leaves"] += 1
            item["depth"] = max(item["depth"], d)
        elif d >= limit:
            item["open"].append([i, d])
        else:
            frontier.extend(((c, 2 * i, d + 1), (c, 2 * i + 1, d + 1)))

    pool = (ProcessPoolExecutor(workers, initializer=configure, initargs=(tuple(links),))
            if workers > 1 and cases else None)
    batch_size = max(128, 64 * workers)
    try:
        while frontier:
            level, frontier = frontier, []
            pending = []
            for c, i, d in level:
                if (c, i, d) in known:
                    account(c, i, d, known[c, i, d])
                else:
                    pending.append((n, c, i, d))
            for off in range(0, len(pending), batch_size):
                batch = pending[off : off + batch_size]
                results = (
                    pool.map(test_box, batch, chunksize=4)
                    if pool
                    else map(test_box, batch)
                )
                with db:
                    for c, i, d, possible, stage in results:
                        db.execute(
                            "INSERT OR IGNORE INTO boxes VALUES(?,?,?,?,?)",
                            (c, i, d, possible, stage),
                        )
                        account(c, i, d, possible)
    finally:
        if pool:
            pool.shutdown(cancel_futures=True)
    for item in stats.values():
        residual = sum((Fraction(1, 2**d) for _, d in item["open"]), Fraction())
        if item["mass"] + residual != 1:
            raise ArithmeticError("partition did not cover its domain")
        item["mass"] = str(item["mass"])
    return stats


def run(n, work, workers, depth, menu):
    configure(menu)
    rules = plan(n)
    dest = work / f"n{n}"
    dest.mkdir(parents=True, exist_ok=True)
    binding = source_id(menu)
    db = sqlite3.connect(dest / "coverage.sqlite")
    try:
        with db:
            db.execute("BEGIN IMMEDIATE")
            db.execute(
                "CREATE TABLE IF NOT EXISTS binding(id TEXT PRIMARY KEY,n INTEGER)"
            )
            previous = db.execute("SELECT id,n FROM binding").fetchall()
            if previous and previous != [(binding, n)]:
                raise ValueError(
                    "different checkpoint sources or n; use a new work directory"
                )
            db.execute("INSERT OR IGNORE INTO binding VALUES(?,?)", (binding, n))
            db.execute(
                "CREATE TABLE IF NOT EXISTS finite(name TEXT PRIMARY KEY,result TEXT)"
            )
        report = dict(plan=rules, source_sha256=binding, finite={}, coverage={})
        name = "adjacent squares"
        row = db.execute("SELECT result FROM finite WHERE name=?", (name,)).fetchone()
        if row:
            data = json.loads(row[0])
        else:
            try:
                data = Fold(n).adjacent()
            except (ArithmeticError, ValueError) as error:
                data = {"open": [str(error)]}
            if not data.get("open"):
                with db:
                    db.execute("INSERT INTO finite VALUES(?,?)", (name, json.dumps(data)))
        report["finite"][name] = data
        report["coverage"] = cover(n, rules["intervals"], db, workers, depth)
    finally:
        db.close()
    complete = not any(
        v.get("open")
        for group in ("finite", "coverage")
        for v in report[group].values()
    )
    if (
        n == 7
        and not complete
        and all(not f.get("open") for f in report["finite"].values())
    ):
        from remark import finish

        try:
            chain = finish(n, report)
        except (ValueError, ArithmeticError) as exc:
            chain = {"open": [str(exc)]}
        if chain is not None:
            report["re_marking"] = chain
            complete = not chain["open"]
    report["status"] = "exhausted-provisional" if complete else "open"
    report["count"] = None
    # Put the list in the same atomic result as its coverage; an open run
    # can never leave a stale list appearing to belong to its new report.
    if complete:
        report["bodies"] = list(face_lists(n, rules["finite_adjacent_squares"]))
        report["count"] = len(report["bodies"])
    save(dest / "result.json", report)
    print(f"{n}: {report['status']}, count={report['count']}, {dest/'result.json'}")
    return complete
