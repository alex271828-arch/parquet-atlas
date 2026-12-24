"""Exhaust marked polygons of sizes 11, 9 and 7.

An admissible corner alphabet determines the collars that must be covered.
Rigid initial folds have finitely many continuations. For the remaining
folds a partition of the phase interval accounts for every possible collar.
Only a complete cover permits emission of the surviving face lists.
"""

import hashlib
import json
import os
import sqlite3
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import monotonic

import flint
from flint import arb, ctx

from .census import VERSION, bind, save, sources
from .combinatorics import ODD, angular_domain, canonical_record, reduce_links

PRECISION = 192
with ctx.workprec(PRECISION):
    pi = arb.pi()
    h = arb(3).sqrt() / 2
one = arb(1)

# Each process handles a single link alphabet at a time. Both ordinary
# passes and the enlarged alphabet use the same fold and cap predicates.
links, words = [], []
cos, sin2 = {}, {}


def enumerate_pass(n, output, workers, run_id):
    """Prove exhaustion for a single mark and export canonical surviving maps."""
    depth = 44 if n == 7 else 46
    start = monotonic()
    domain = audit_domain(n)
    cfg = configuration(n, depth, domain["retained"], run_id)
    mode = bind(output / "marked-configuration.json", cfg)
    status = dict(
        n=n,
        pass_number=n,
        method="marked-face geometric enumeration",
        visibility="nonempty closed kernel",
        checkpoint_mode=mode,
        enumeration_exhausted=False,
        provisional=True,
    )
    save(output / "summary.json", dict(status, run_state="running"))
    save(output / "link-domain.json", domain)
    proof_work = output / "proof"
    complete = prove_mark(n, proof_work, workers, depth, domain["retained"])
    report_path = proof_work / f"n{n}" / "result.json"
    report = json.loads(report_path.read_text())
    if report["source_sha256"] != cfg["proof_source_sha256"] or report["plan"]["n"] != n:
        raise ValueError("proof report binding mismatch")
    with sqlite3.connect(report_path.with_name("coverage.sqlite")) as database:
        status["dyadic_intervals_recorded"] = database.execute(
            "SELECT COUNT(*) FROM boxes"
        ).fetchone()[0]
    status.update(
        proof_report=str(report_path.relative_to(output)),
        proof_report_sha256=sha(report_path.read_bytes()),
        retained_vertex_links=domain["retained_count"],
    )
    catalogue = output / "candidates.jsonl"
    if complete and report["status"] == "exhausted-provisional":
        ids, rows = set(), []
        for item in report["bodies"]:
            origin = dict(
                source="marked-face geometric enumeration",
                marked_face=n,
                construction=item["name"],
                proof_source_sha256=cfg["proof_source_sha256"],
            )
            if "augmented_sides" in item:
                origin["augmented_sides"] = item["augmented_sides"]
            if max(map(len, item["faces"])) != n:
                raise ValueError("exported construction outside the pass")
            row = canonical_record(item["faces"], origin)
            if row["candidate_id"] in ids:
                raise ValueError("isomorphic constructions reached the candidate export")
            ids.add(row["candidate_id"])
            rows.append(json.dumps(row, separators=(",", ":")) + "\n")
        if len(rows) != report["count"]:
            raise ValueError("candidate export count mismatch")
        tmp = catalogue.with_suffix(".tmp")
        tmp.write_text("".join(rows))
        os.replace(tmp, catalogue)
        status.update(
            run_state="complete",
            enumeration_exhausted=True,
            count=len(rows),
            candidates=len(rows),
            candidate_count=len(rows),
            catalogue_sha256=sha(catalogue.read_bytes()),
        )
    else:
        catalogue.unlink(missing_ok=True)
        status.update(run_state="open", count=None)
    status["wall_seconds"] = monotonic() - start
    save(output / "summary.json", status)
    return status


def exclude_odd(pass7, pass9, output, workers, run_id):
    """Repeat the odd-mark proofs in the enlarged alphabets for maxima 8 and 10."""
    start = monotonic()
    inputs, bindings = {}, {}
    for k, folder in ((7, pass7), (9, pass9)):
        inputs[k], bindings[str(k)] = complete_output(folder, k, run_id)
    domains = {n: audit_domain(n) for n in (8, 10)}
    # The proof for maximum 10 also covers the smaller alphabet at 8.
    # Check containment explicitly after both independent domain reductions.
    menu = domains[10]["retained"]
    if not set(domains[8]["retained"]).issubset(menu):
        raise ValueError("the maximum-10 alphabet does not cover maximum 8")
    depths = {"7": 44, "9": 46}
    cfg = dict(
        configuration(10, depths, menu, run_id),
        inputs=bindings,
        purpose="odd marks in even passes",
    )
    mode = bind(output / "marked-configuration.json", cfg)
    summary = dict(
        method="odd marks in the full even-pass domains",
        checkpoint_mode=mode,
        run_state="running",
        enumeration_exhausted=False,
        provisional=True,
        inputs=bindings,
        proof_source_sha256=cfg["proof_source_sha256"],
        domains={},
        proofs={},
        excluded_sizes={},
    )
    path = output / "summary.json"
    save(path, summary)
    for n, data in domains.items():
        dest = output / f"link-domain-{n}.json"
        save(dest, data)
        summary["domains"][str(n)] = dict(
            file=dest.name, sha256=sha(dest.read_bytes()), retained_count=data["retained_count"]
        )

    for mark in (7, 9):
        # Repeating the entire interval cover here is essential. Checking
        # only the links incident to the odd mark does not constrain its caps.
        finished = prove_mark(mark, output / "proof", workers, depths[str(mark)], menu)
        rel = Path("proof") / f"n{mark}" / "result.json"
        raw = (output / rel).read_bytes()
        result = json.loads(raw)
        if result["source_sha256"] != cfg["proof_source_sha256"] or result["plan"]["n"] != mark:
            raise ValueError(f"ambient proof binding mismatch for {mark}")
        summary["proofs"][str(mark)] = dict(proof_report=str(rel), proof_report_sha256=sha(raw))
        if not finished or result["status"] != "exhausted-provisional":
            summary.update(run_state="open", wall_seconds=monotonic() - start)
            save(path, summary)
            return summary
        if result["bodies"] != inputs[mark]["bodies"] or any(
            max(map(len, item["faces"])) != mark for item in result["bodies"]
        ):
            raise ValueError(f"ambient proof at {mark} leaves extra possibilities")
        summary["proofs"][str(mark)]["map_count"] = result["count"]
        save(path, summary)

    summary.update(
        run_state="complete",
        enumeration_exhausted=True,
        excluded_sizes={"8": [7], "10": [7, 9]},
        wall_seconds=monotonic() - start,
    )
    save(path, summary)
    return summary


def complete_output(folder, mark, run_id):
    """Check the source and domain bindings of the current odd-pass reports."""
    summary = json.loads((folder / "summary.json").read_text())
    cfg = json.loads((folder / "marked-configuration.json").read_text())
    menu = audit_domain(mark)["retained"]
    if cfg != configuration(mark, cfg["depth"], menu, run_id):
        raise ValueError(f"pass {mark} uses a different solver or alphabet")
    rel = Path("proof") / f"n{mark}" / "result.json"
    raw = (folder / rel).read_bytes()
    results = json.loads(raw)
    if (
        summary["visibility"] != "nonempty closed kernel"
        or not summary["enumeration_exhausted"]
        or summary["pass_number"] != mark
        or summary["proof_report"] != str(rel)
        or sha(raw) != summary["proof_report_sha256"]
        or results["source_sha256"] != cfg["proof_source_sha256"]
        or results["plan"]["n"] != mark
        or results["status"] != "exhausted-provisional"
        or not results["bodies"]
        or len(results["bodies"]) != results["count"]
        or summary["candidates"] != results["count"]
        or sha((folder / "candidates.jsonl").read_bytes()) != summary["catalogue_sha256"]
    ):
        raise ValueError(f"incomplete or unbound proof for {mark}")
    return results, dict(
        proof_report_sha256=sha(raw), catalogue_sha256=summary["catalogue_sha256"]
    )


def sha(data):
    return hashlib.sha256(data).hexdigest()


def proof_sources(menu):
    # Both auxiliary marks use the same enlarged alphabet at maximum 10.
    maximum = max(map(max, menu))
    return sources(("ambient" if maximum == 10 else maximum,))


def configuration(n, depth, menu, run_id):
    return dict(
        version=VERSION,
        n=n,
        run_id=run_id,
        depth=depth,
        sources=proof_sources(menu),
        proof_source_sha256=source_id(menu),
        python_flint=flint.__version__,
        flint=flint.__FLINT_VERSION__,
    )


# Admissible link alphabets and propagation from a rigid corner.


def audit_domain(n):
    """Reduce the full alphabet, including smaller odd sizes for the auxiliary proof."""
    if n not in range(7, 12):
        raise ValueError("expected a maximum from 7 through 11")
    sizes = tuple(range(3, n + 1))
    _, _, words = angular_domain(sizes)
    excluded, results = set(), []
    # Every trivalent corner at an odd marked face determines the initial
    # fold up to reflection. Keep both signs at every subsequent step.
    # A failure to decide a corner is not evidence against that corner.
    with ctx.workprec(512):
        for marked in range(7, n + 1, 2):
            local = sorted(w for w in words if marked in w)
            solver = Corona(local, marked)
            for sig in local:
                if len(sig) != 3:
                    continue
                i = sig.index(marked)
                row = solver.run(sig[(i + 1) % 3], sig[(i + 2) % 3])
                results.append(row)
                if row["status"] == "EXCLUDED" and row["stats"]["possible_closures"] == 0:
                    excluded.add(sig)
    retained, rounds = reduce_links(words - excluded)
    return dict(
        allowed_face_sizes=sizes,
        degrees=[3, 4, 5],
        initial_count=len(words),
        corona_excluded=sorted(excluded),
        corona_results=results,
        walk_rounds=rounds,
        retained=retained,
        retained_count=len(retained),
        degree_five=[x for x in retained if len(x) == 5],
    )


class Corona:
    def __init__(self, links, n):
        self.n = n
        self.c = (2 * arb.pi() / n).cos()
        self.s = (2 * arb.pi() / n).sin()
        sizes = set(k for w in links for k in w)
        self.cos = {k: (arb.pi() * (1 - arb(2) / k)).cos() for k in sizes}
        self.sin = {k: (arb.pi() * (1 - arb(2) / k)).sin() for k in sizes}
        self.cos[4], self.sin[4] = arb(0), arb(1)
        words = set()
        for link in links:
            for orient in (link, link[::-1]):
                for i, size in enumerate(orient):
                    if size == n:
                        words.add(orient[i:] + orient[:i])
        self.options = defaultdict(list)
        for w in sorted(words):
            if len(w) not in (3, 4):
                raise ValueError(f"Unsupported corner {w} at mark {n}")
            self.options[w[1]].append(w)

    def initial(self, p, q):
        cp, sp, cq = self.cos[p], self.sin[p], self.cos[q]
        x = -(cq + cp * self.c) / (sp * self.s)
        z2 = 1 - x * x
        if not z2 > 0:
            raise ArithmeticError("Initial rigid corner not certified nondegenerate")
        return x, z2.sqrt()

    def step(self, p, x, z, w, stats):
        q = w[-1]
        cp, sp, cq, sq = self.cos[p], self.sin[p], self.cos[q], self.sin[q]
        c, s = self.c, self.s
        stats["transitions_tested"] += 1
        if len(w) == 3:
            residual = -sp * x * s - cp * c - cq
            if not residual.contains(0):
                stats["rigid_mismatches"] += 1
                return []
            return [((sp * x * c - cp * s) / sq, sp * z / sq)]
        r = w[2]
        a, b = sq * (sp * x * c - cp * s), sq * sp * z
        d = self.cos[r] + cq * (sp * x * s + cp * c)
        norm = a * a + b * b
        if not norm > 0:
            raise ArithmeticError("Circle-line normal may vanish")
        disc = norm - d * d
        if disc < 0:
            stats["negative_discriminants"] += 1
            return []
        if not disc > 0:
            stats["tangent_enclosures"] += 1
        f = disc.nonnegative_part().sqrt() / norm
        return [
            (d * a / norm - b * f, d * b / norm + a * f),
            (d * a / norm + b * f, d * b / norm - a * f),
        ]

    def add(self, states, p, x, z):
        # Floating-point conversions only choose a bucket. Every member is
        # retained inside the coordinatewise rigorous union of that bucket.
        key = (p, round(float(x.mid()), 11), round(float(z.mid()), 11))
        if key in states:
            oldx, oldz = states[key]
            states[key] = oldx.union(x), oldz.union(z)
        else:
            states[key] = x, z

    def run(self, p, q, max_states=500000):
        stats = dict(
            transitions_tested=0,
            rigid_mismatches=0,
            negative_discriminants=0,
            tangent_enclosures=0,
            closure_mismatches=0,
            possible_closures=0,
        )
        result = dict(seed=[self.n, p, q], bits=ctx.prec, stats=stats)
        try:
            x0, z0 = self.initial(p, q)
            first = self.step(p, x0, z0, (self.n, p, q), stats)
            if len(first) != 1:
                raise ArithmeticError("Trivalent seed is unresolved")
            states = {}
            self.add(states, q, *first[0])
            result["layer_counts"] = [1]
            for i in range(1, self.n):
                following = {}
                for (pnow, _, _), (x, z) in states.items():
                    for w in self.options[pnow]:
                        if i == self.n - 1 and w[-1] != p:
                            continue
                        for xx, zz in self.step(pnow, x, z, w, stats):
                            if i == self.n - 1:
                                if xx.overlaps(x0) and zz.overlaps(z0):
                                    stats["possible_closures"] += 1
                                else:
                                    stats["closure_mismatches"] += 1
                            else:
                                self.add(following, w[-1], xx, zz)
                states = following
                result["layer_counts"].append(len(states))
                if len(states) > max_states:
                    raise ArithmeticError("State resource bound reached")
            result["status"] = "EXCLUDED" if stats["possible_closures"] == 0 else "NOT_EXCLUDED"
        except ArithmeticError as exc:
            result["status"] = "UNRESOLVED"
            result["reason"] = str(exc)
        return result


# Finite folds and a complete dyadic phase partition.


def prove_mark(n, work, workers, depth, menu):
    """Keep the parent and worker precisions identical, restoring the caller on exit."""
    with ctx.workprec(PRECISION):
        configure(menu)
        return _prove_mark(n, work, workers, depth, menu)


def _prove_mark(n, work, workers, depth, menu):
    rules = plan(n)
    dest = work / f"n{n}"
    dest.mkdir(parents=True, exist_ok=True)
    binding = source_id(menu)
    db = sqlite3.connect(dest / "coverage.sqlite")
    try:
        with db:
            db.execute("BEGIN IMMEDIATE")
            db.execute("CREATE TABLE IF NOT EXISTS binding(id TEXT PRIMARY KEY,n INTEGER)")
            previous = db.execute("SELECT id,n FROM binding").fetchall()
            if previous and previous != [(binding, n)]:
                raise ValueError("Checkpoint source or mark changed. Use a new work directory.")
            db.execute("INSERT OR IGNORE INTO binding VALUES(?,?)", (binding, n))
            db.execute("CREATE TABLE IF NOT EXISTS finite(name TEXT PRIMARY KEY,result TEXT)")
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
        v.get("open") for group in ("finite", "coverage") for v in report[group].values()
    )
    if n == 7 and not complete and all(not f.get("open") for f in report["finite"].values()):
        from .heptagon import finish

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
        report["bodies"] = list(face_lists(n))
        report["count"] = len(report["bodies"])
    save(dest / "result.json", report)
    print(f"{n}: {report['status']}, count={report['count']}, {dest / 'result.json'}")
    return complete


def plan(n):
    if n not in ODD or not links:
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
    cases += [f"{kind}-{v}" for kind in ("corner", "edge") for v in sizes]
    return dict(
        n=n,
        marked_links=marked,
        square_cap="odd parity",
        triangular_cap="phase cover",
        mixed=mixed,
        finite_adjacent_squares=True,
        intervals=cases,
    )


def face_lists(n):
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
    for k in range(n // 2 + 1):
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


def source_id(menu):
    """Bind the interval database to this code and the actual cap alphabet."""
    digest = hashlib.sha256(f"{flint.__version__}/{flint.__FLINT_VERSION__}".encode())
    digest.update(json.dumps(proof_sources(menu), sort_keys=True).encode())
    digest.update(json.dumps(menu, separators=(",", ":")).encode())
    return digest.hexdigest()


def configure(menu):
    """Initialize the parent and all interval workers for this alphabet."""
    ctx.prec = PRECISION
    links[:] = [tuple(w) for w in menu]
    words[:] = [w for link in links for w in (link, link[::-1])]
    cos.clear()
    sin2.clear()
    for k in sorted({k for link in links for k in link}):
        cos[k] = (pi * (k - 2) / k).cos()
        sin2[k] = 1 - cos[k] * cos[k]
    cos[0] = arb(1)
    fans.cache_clear()
    angle_bounds.cache_clear()
    engine.cache_clear()


def cover(n, cases, db, workers, limit):
    """Account for each closed dyadic cell by exclusion, bisection or an open leaf."""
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
    stats = {
        c: dict(mass=Fraction(), leaves=0, depth=0, first_depth=first, open=[]) for c in cases
    }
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

    pool = (
        ProcessPoolExecutor(workers, initializer=configure, initargs=(tuple(links),))
        if workers > 1 and cases
        else None
    )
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
                results = pool.map(test_box, batch, chunksize=4) if pool else map(test_box, batch)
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
            if remaining and d >= 2 * (n - 1):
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


@lru_cache(None)
def engine(n, case):
    if case.startswith("tri-"):
        return TriangularRim(n, 4 if case == "tri-TQ" else 5)
    return Fold(n)


# Transport around a marked polygon and closure of the triangular rim.


def square(x):
    if not x.is_finite():
        raise ArithmeticError("nonfinite square input")
    return (x * x).nonnegative_part()


class Fold:
    """Transport unit edge rays around a base with square and triangle neighbours."""

    def __init__(self, n):
        self.n = n
        self.C, self.S = (2 * pi / n).cos(), (2 * pi / n).sin()
        # Allowed connector sizes for the ordered pair of edge neighbours.
        self.turns = {}
        for word in links:
            for seq in (word, word[::-1]):
                for i, side in enumerate(seq):
                    if side != n:
                        continue
                    others = seq[i + 1 :] + seq[:i]
                    if len(others) not in (2, 3):
                        raise ValueError("unsupported base degree")
                    self.turns.setdefault((others[0], others[-1]), set()).add(
                        others[1] if len(others) == 3 else 0
                    )
        self.sizes = sorted(set(v for pair in self.turns for v in pair))
        self.c = {k: cos[k] for k in self.sizes}
        self.s = {k: (1 - self.c[k] ** 2).sqrt() for k in self.sizes}
        self.c[3], self.s[3] = arb(1) / 2, arb(3).sqrt() / 2
        if 4 in self.c:
            self.c[4], self.s[4] = arb(0), arb(1)
        self.frames = []
        for i in range(n):
            a = (2 * i + 1) * pi / n
            self.frames.append(((-a.sin(), a.cos(), arb(0)), (a.cos(), a.sin(), arb(0))))

    def state(self, i, p, x, z):
        unit = arb(-1).union(arb(1))
        x, z = x.intersection(unit), z.intersection(unit)
        for _ in range(2):
            if x > 0 or x < 0:
                root = (1 - square(z)).nonnegative_part().sqrt()
                x = x.intersection(root if x > 0 else -root)
            if z > 0 or z < 0:
                root = (1 - square(x)).nonnegative_part().sqrt()
                z = z.intersection(root if z > 0 else -root)
        if not x.is_finite() or not z.is_finite():
            raise ArithmeticError("nonfinite state enclosure")
        t, n = self.frames[i % self.n]
        cp, sp = self.c[p], self.s[p]
        transverse = (sp * x * n[0], sp * x * n[1], sp * z)
        start = tuple(transverse[j] + cp * t[j] for j in range(3))
        end = tuple(transverse[j] - cp * t[j] for j in range(3))
        return p, x, z, start, end

    def _roots(self, state, q, r):
        p, x, z = state[:3]
        cp, sp, cq, sq = self.c[p], self.s[p], self.c[q], self.s[q]
        a, b = sq * (sp * x * self.C - cp * self.S), sq * sp * z
        d = self.c[r] + cq * (sp * x * self.S + cp * self.C)
        # norm is the squared length of the circle-line normal. The
        # minimum of the concave quadratic on [-1,1] occurs at an endpoint.
        lower = square(sq) * square(sp * self.C - abs(cp) * self.S)
        norm = (square(a) + square(b)).intersection(lower.union(arb(2)))
        if not norm > 0:
            raise ArithmeticError("uncertain circle-line normal")
        disc = norm - square(d)
        if disc < 0:
            return []
        f = disc.nonnegative_part().sqrt() / norm
        return [
            (d * a / norm - b * f, d * b / norm + a * f),
            (d * a / norm + b * f, d * b / norm - a * f),
        ]

    def step(self, state, q, r):
        # Express the incoming enclosure as one continuous angular arc.
        # This preserves the unit-circle correlation through successive folds.
        p, x, z = state[:3]
        raw = self._roots(state, q, r)
        if len(raw) != 2 or (x.is_exact() and z.is_exact()):
            return raw
        theta0 = arb.atan2(z.mid(), x.mid())
        cx, cz = theta0.cos(), theta0.sin()
        along = cx * x + cz * z
        if not along > 0:
            return raw
        phase = theta0 + arb.atan2(cx * z - cz * x, along)
        lo, hi = phase.lower(), phase.upper()
        if not phase.is_finite() or hi - lo > 1:
            return raw
        X, Z = phase.cos(), phase.sin()
        arc = (p, X, Z)
        whole = self._roots(arc, q, r)
        if len(whole) != 2:
            return raw
        sp, sq, cp, cq = self.s[p], self.s[q], self.c[p], self.c[q]
        a = sq * (sp * X * self.C - cp * self.S)
        b = sq * sp * Z
        ends = None
        for h, (xx, zz) in enumerate(whole):
            dt = sq * sp * (-Z * self.C * xx + X * zz) + cq * sp * Z * self.S
            du = b * xx - a * zz
            if du.contains(0):
                continue
            # Nonzero du on both root sheets over the arc separates
            # the roots. A discriminant-zero boundary would force du=0.
            if ends is None:
                ends = [self._roots((p, t.cos(), t.sin()), q, r) for t in (lo, hi)]
            if any(len(v) != 2 for v in ends):
                continue
            deriv = -dt / du
            if not deriv.is_finite():
                continue
            for j, rate in enumerate((-zz * deriv, xx * deriv)):
                v0, v1 = ends[0][h][j], ends[1][h][j]
                bound = (
                    v0.union(v1) if not rate.contains(0) else v0 + rate * (arb(0).union(hi - lo))
                )
                coords = list(raw[h])
                coords[j] = coords[j].intersection(bound)
                raw[h] = tuple(coords)
        return raw

    def boundary(self, states, connectors):
        # Follow the outer portion of each regular face using its turn angle.
        edges = []
        sectors = []

        def arc(size, before, previous, current, count):
            for j in range(count):
                if edges:
                    sectors.append((size,) if j else before)
                ray = tuple(-2 * self.c[size] * x - y for x, y in zip(current, previous))
                edges.append(ray)
                previous, current = current, ray

        for i, st in enumerate(states):
            p = st[0]
            t = self.frames[i % self.n][0]
            if p >= 4:
                prior = connectors[i - 1] if i else 0
                arc(p, (prior or p, p), neg(t), st[3], p - 3)
            if i == len(connectors):
                break
            r = connectors[i]
            if r:
                nxt = states[i + 1]
                before = (p, r) if p >= 4 else (connectors[i - 1], 3, r)
                arc(r, before, neg(nxt[3]), st[4], r - 2)
        return edges, sectors

    def local(self, states, rs):
        i = len(states) - 1
        if rs[-1] and link_crosses(
            neg(self.frames[(i - 1) % self.n][0]),
            self.frames[i % self.n][0],
            states[-1][3],
            states[-2][4],
        ):
            return False
        edges, sectors = self.boundary(states, rs)
        # Only tests near the last transition can be new.
        prev = None
        for i in range(max(0, len(sectors) - 5), len(sectors)):
            l, e = neg(edges[i]), edges[i + 1]
            cur = allowed(sectors[i], dot(l, e))
            if not cur:
                return False
            if prev is not None and not compatible(neg(edges[i - 1]), edges[i], e, prev, cur):
                return False
            prev = cur
        if len(sectors) >= 2:
            if not chain(edges, sectors):
                return False
            if not chain(
                [neg(e) for e in reversed(edges)],
                [tuple(reversed(v)) for v in reversed(sectors)],
            ):
                return False
        return True

    def half(self, states, rs, first_connector, connector_sizes, edge_sizes):
        if len(states) == 1 + self.n // 2:
            yield states, rs
            return
        prev = states[-1]
        for q in edge_sizes:
            for r in self.turns.get((prev[0], q), set()) & connector_sizes:
                if len(states) == 1 and first_connector and r != first_connector:
                    continue
                for x, z in self.step(prev, q, r):
                    path = states + [self.state(len(states), q, x, z)]
                    corners = rs + [r]
                    if self.local(path, corners):
                        yield from self.half(
                            path, corners, first_connector, connector_sizes, edge_sizes
                        )

    def joined_rings(self, case, angle):
        """Join opposite half walks at the last connector of an odd base."""
        if self.n % 2 == 0:
            raise ValueError("odd base required")
        # Partition by the least nontriangular connector, or, in its
        # absence, the least nontriangular edge face. No trivalent here.
        kind, *size = case.split("-")
        k = int(size[0]) if size else 4
        connector_sizes = {3} if kind == "edge" else {3} | {v for v in self.sizes if v >= k}
        edge_sizes = (
            {3} | {v for v in self.sizes if v >= k} if kind == "edge" else set(self.sizes)
        )
        seed = self.state(0, k if kind == "edge" else 3, angle.cos(), angle.sin())
        right = list(
            self.half([seed], [], 3 if kind == "edge" else k, connector_sizes, edge_sizes)
        )
        if not right:
            return False
        for left, lr in self.half(
            [seed], [], 3 if kind == "edge" else 0, connector_sizes, edge_sizes
        ):
            # Reflect the left construction to recover actual forward frames.
            left_forward = [
                self.state(self.n - i, s[0], s[1], s[2])
                for i, s in reversed(list(enumerate(left))[1:])
            ]
            for path, rseq in right:
                a, b = path[-1], left_forward[0]
                gap = dot(a[4], b[3])
                for r in self.turns.get((a[0], b[0]), set()) & connector_sizes:
                    if not gap.overlaps(cos[r]):
                        continue
                    whole = path + left_forward + [seed, path[1]]
                    cs = rseq + [r] + lr[::-1] + rseq[:1]
                    e, s = self.boundary(whole, cs)
                    period = sum(st[0] - 3 for st in whole[: self.n]) + sum(
                        r - 2 for r in cs[: self.n]
                    )
                    e, s = e[: period + 1], s[:period]
                    if len(e) != period + 1 or len(s) != period:
                        raise ArithmeticError("Incomplete collar boundary")
                    yield whole[: self.n], cs[: self.n], e, s

    def possible(self, case, angle, check_cap):
        for _, __, edges, sectors in self.joined_rings(case, angle):
            i = next((i for i, s in enumerate(sectors) if len(s) == 3), None)
            if i is None:
                return True
            edges = edges[i:-1] + edges[:i] + [edges[i]]
            sectors = sectors[i:] + sectors[:i]
            if check_cap(edges, sectors):
                return True
        return False

    def adjacent(self):
        """All rooted branches beginning at the end of an equal-face run."""
        self.count = Counter()
        self.open_patterns = set()
        for p in self.sizes:
            if 0 not in self.turns.get((p, p), set()):
                continue
            # The shared outgoing ray is symmetric about the meridian of
            # the common base vertex. Reflect to take its height positive.
            x = -self.c[p] / self.s[p] * (1 + self.C) / self.S
            if not (1 - x * x) > 0:
                raise ArithmeticError("unresolved fixed fold")
            z = (1 - x * x).sqrt()
            start = [self.state(i, p, x, z) for i in (0, 1)]
            # An entirely equal collar has already been treated analytically
            # for squares. The pentagonal uniform belt must itself be tested.
            if p != 4:
                self._close_adjacent(
                    [self.state(i, p, x, z) for i in range(self.n)], [0] * (self.n - 1)
                )
            for q in self.sizes:
                if q == p:
                    continue
                for r in self.turns.get((p, q), set()) - {0}:
                    for x2, z2 in self.step(start[-1], q, r):
                        self._grow(start + [self.state(2, q, x2, z2)], [0, r])
        return {"branches": dict(self.count), "open": sorted(self.open_patterns)}

    def _grow(self, states, rs):
        if len(states) == self.n:
            self._close_adjacent(states, rs)
            return
        prev = states[-1]
        choices = [(q, r) for q in self.sizes for r in self.turns.get((prev[0], q), set())]
        for q, r in choices:
            if r:
                roots = self.step(prev, q, r)
            else:
                fixed = -self.c[q] / self.s[q] * (1 + self.C) / self.S
                if prev[0] != q:
                    raise ArithmeticError("unsupported asymmetric trivalent corner")
                if not prev[1].overlaps(fixed):
                    continue
                roots = [(fixed, prev[2])]
            for x, z in roots:
                path = states + [self.state(len(states), q, x, z)]
                corners = rs + [r]
                if self.local(path, corners):
                    self._grow(path, corners)

    def _close_adjacent(self, states, rs):
        a, b = states[-1], states[0]
        for r in self.turns.get((a[0], b[0]), set()):
            if r == 0:
                if not (a[0] == b[0] and a[1].overlaps(b[1]) and a[2].overlaps(b[2])):
                    continue
            elif not dot(a[4], b[3]).overlaps(cos[r]):
                continue
            path = states + [b]
            corners = rs + [r]
            if not self.local(path, corners) or not self.local(
                path + states[1:2], corners + rs[:1]
            ):
                continue
            edges, sectors = self.boundary(path, corners)
            period = sum(st[0] - 3 for st in states) + sum(max(0, r - 2) for r in corners)
            edges, sectors = edges[: period + 1], sectors[:period]
            if len(edges) != period + 1 or len(sectors) != period:
                raise ArithmeticError("incomplete rim walk")
            anchor = b[0] - 4
            edges = edges[anchor:-1] + edges[:anchor] + [edges[anchor]]
            sectors = sectors[anchor:] + sectors[:anchor]
            self.count["collars"] += 1
            expected = {
                (4, 4): (self.n,),
                (4, 3): (self.n, 3),
                (3, 4): (3, self.n),
                (3, 3, 3): (3,),
            }
            for fans, spokes, rim in layers(edges, sectors):
                self.count["caps"] += 1
                sizes = tuple(st[0] for st in states)
                if (
                    4 in corners
                    or any(sizes[i] == sizes[i - 1] == 3 for i in range(self.n))
                    or any(expected.get(s) != f for s, f in zip(sectors, fans))
                ):
                    self.open_patterns.add(str((sizes, corners, fans)))


def fits(values, face, left, right):
    incoming = (left, face) if left else (face,)
    outgoing = (face, right) if right else (face,)
    return cap_edge_fits(*values, incoming, outgoing)


def options(face):
    return (0, 3, 4, 5) if face == 3 else (0, 3)


class Refine(ArithmeticError):
    pass


class TriangularRim:
    """A uniform triangular collar in apex apothem offsets and heights."""

    def __init__(self, sides, anchor):
        self.n = sides
        self.anchor = anchor
        delta = 2 * pi / sides
        self.s, self.c = delta.sin(), delta.cos()
        self.m = (1 + self.c) / (2 * self.s)
        self.versine = {i: 1 - (i * delta).cos() for i in (2, 3)}

    def line(self, p):
        x, z = p
        r = self.m + x
        a, b = self.m - self.c * r, -z
        d = -self.s * r / 2 - one / 4
        return a, b, d, a * a + b * b

    def first(self, p):
        a, b, d, norm = self.line(p)
        if not norm > 0:
            raise Refine
        rad = 3 * norm / 4 - d * d
        if rad < 0:
            return
        root = rad.nonnegative_part().sqrt()
        for v in (root, -root):
            yield ((d * a - v * b) / norm, (d * b + v * a) / norm)

    def extend(self, p, q):
        # The previous state is itself a solution by symmetry. The other
        # intersection lies opposite it across the midpoint of the chord.
        yield p
        a, b, d, norm = self.line(q)
        if not norm > 0:
            raise Refine
        yield (2 * d * a / norm - p[0], 2 * d * b / norm - p[1])

    def dist(self, p, q, i):
        x, z = p
        y, w = q
        return (
            (x - y) * (x - y)
            + (z - w) * (z - w)
            + 2 * (self.m + x) * (self.m + y) * self.versine[i]
        )

    def edge(self, data):
        p, q, r, t = data
        g = 1 - self.dist(p, r, 2) / 2
        k = self.dist(q, t, 2) / 2 - 1
        j = (3 - 2 * g + 2 * k - self.dist(p, t, 3)) / 2
        return g, k, j - g * k

    def possible(self, phase):
        p = (h * phase.cos(), h * phase.sin())
        for q in self.first(p):
            for r in self.extend(p, q):
                for t in self.extend(q, r):
                    first_edge = self.edge((p, q, r, t))
                    for right in options(self.anchor):
                        if not fits(first_edge, self.anchor, 3, right):
                            continue
                        face = right or self.anchor
                        left = self.anchor if right else 0
                        for last in self.extend(r, t):
                            second = self.edge((q, r, t, last))
                            for end in options(face):
                                if fits(second, face, left, end):
                                    yield (p, q, r, t, last), face, end

    def unresolved(self, phase):
        for row, face, end in self.possible(phase):
            following = end or face
            left = face if end else 0
            for last in self.extend(*row[-2:]):
                third = self.edge((*row[-3:], last))
                if any(fits(third, following, left, other) for other in options(following)):
                    return True
        return False

    def halves(self, states):
        if len(states) == 1 + self.n // 2:
            yield states
            return
        roots = self.first(states[-1]) if len(states) == 1 else self.extend(*states[-2:])
        for v in roots:
            yield from self.halves(states + [v])

    def cap(self, points):
        # Directed rim edge from U_i to U_(i+1).
        edges = [
            tuple(b - a for a, b in zip(points[i], points[(i + 1) % self.n]))
            for i in range(self.n)
        ]
        opts = []
        for i in range(self.n):
            l = neg(edges[i - 1])
            r = edges[i]
            choices = []
            for f in ((3,), (4,), (5,), (3, 3), (3, 4), (4, 3), (3, 5), (5, 3)):
                if i == 1 and f != (3, self.anchor):
                    continue
                if len(f) == 1:
                    if dot(l, r).overlaps(cos[f[0]]):
                        choices.append((f, r, l))
                else:
                    rays = tips(l, r, cos[f[0]], cos[f[1]])
                    if rays is None:
                        choices.append((f, None, None))
                    else:
                        choices.extend((f, v, v) for v in rays)
            if not choices:
                return False
            opts.append(choices)
        layers = []
        for i in range(self.n):
            layer = []
            for f, _, v in opts[i]:
                possible = set()
                for k, (g, w, _) in enumerate(opts[(i + 1) % self.n]):
                    if f[-1] != g[0]:
                        continue
                    if v is None or w is None or raymatch(transfer(v, edges[i], f[-1]), w):
                        possible.add(k)
                layer.append(possible)
            if not any(layer):
                return False
            layers.append(layer)
        return cycle_closes(layers)

    def full_ring_possible(self, angle):
        """Strengthen a surviving local window by imposing odd-cycle closure."""
        if self.n % 2 == 0:
            raise ValueError("odd base required")
        p = (h * angle.cos(), h * angle.sin())
        halves = list(self.halves([p]))
        for right in halves:
            for left in halves:
                x, z = right[-1]
                y, w = left[-1]
                dist = (
                    (x - y) * (x - y)
                    + (z - w) * (z - w)
                    + 2 * (self.m + x) * (self.m + y) * (1 - self.c)
                )
                if not dist.contains(1):
                    continue
                states = right + left[:0:-1]
                points = [
                    (
                        (self.m + u) * (2 * pi * i / self.n).cos(),
                        (self.m + u) * (2 * pi * i / self.n).sin(),
                        v,
                    )
                    for i, (u, v) in enumerate(states)
                ]
                if self.cap(points):
                    return True
        return False


# Local completion of the exposed boundary by regular faces.


@lru_cache(None)
def fans(supplied):
    """Complementary sectors in incoming-to-outgoing boundary order."""
    return sorted(
        {
            tuple(reversed((w + w)[i + len(supplied) : i + len(w)]))
            for w in words
            for i in range(len(w))
            if len(w) >= len(supplied) and tuple((w + w)[i : i + len(supplied)]) == supplied
        }
    )


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), arb(0))


def neg(a):
    return tuple(-t for t in a)


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


@lru_cache(None)
def angle_bounds(fan):
    # Necessary spherical distances between endpoints of the cap path.
    angles = [Fraction(k - 2, k) for k in fan]
    total = sum(angles)
    lo = max(0, 2 * max(angles) - total)
    hi = min(1, total)
    return (
        (pi * hi.numerator / hi.denominator)
        .cos()
        .union((pi * lo.numerator / lo.denominator).cos())
    )


def allowed(supplied, g):
    return [
        f
        for f in fans(supplied)
        if (
            g.contains(1)
            if not f
            else g.overlaps(cos[f[0]])
            if len(f) == 1
            else g.overlaps(angle_bounds(f))
        )
    ]


def compatible(l, e, f, left, right):
    # Cap fan words are in boundary order, from the previous rim edge to the next.
    g, k = dot(l, e), dot(e, f)
    j = dot(l, f)
    B = j - g * k
    return any(cap_edge_fits(g, k, B, u, v) for u in left for v in right)


def cap_edge_fits(g, k, B, u, v):
    """Test a single common face, given end fan words and three dot products."""
    if not u or not v:
        return True  # A pinched rim is inconclusive here.
    s = u[-1]
    if s != v[0]:
        return False
    co = cos[s]
    U = None if len(u) > 2 else cos[u[0] if len(u) == 2 else 0] - co * g
    V = None if len(v) > 2 else cos[v[-1] if len(v) == 2 else 0] + co * k
    A, D = 1 - g * g, 1 - k * k
    if U is not None and A * sin2[s] - U * U < 0:
        return False
    if V is not None and D * sin2[s] - V * V < 0:
        return False
    if U is not None and V is not None:
        det = (A * D - B * B) * sin2[s] - D * U * U + 2 * B * U * V - A * V * V
        if not det.contains(0):
            return False
        if s == 3 and u == (5, 3) and v == (3, 5):
            t = (arb(5).sqrt() - 1) / 2
            gap = 2 - 2 * (B + g * k) + t * t + 2 * t * (g - k)
            if not gap.contains(0) and not gap.contains(1):
                return False
    return True


def tips(l, r, c1, c2):
    g = dot(l, r)
    den = 1 - g * g
    if not den > 0:
        return None
    a = (c1 - c2 * g) / den
    b = (c2 - c1 * g) / den
    disc = 1 - c1 * c1 - c2 * c2 - g * g + 2 * c1 * c2 * g
    if disc < 0:
        return []
    scale = disc.nonnegative_part().sqrt() / den
    perp = tuple(
        l[(i + 1) % 3] * r[(i + 2) % 3] - l[(i + 2) % 3] * r[(i + 1) % 3] for i in range(3)
    )
    mid = tuple(a * x + b * y for x, y in zip(l, r))
    return [tuple(x + t * y for x, y in zip(mid, perp)) for t in (scale, -scale)]


def raymatch(p, q):
    return all(x.overlaps(y) for x, y in zip(p, q))


def carry(edges, choices, i, size, prev):
    if i == len(choices):
        return True
    right = edges[i + 1]
    for word in choices[i]:
        if not word:
            return True
        if word[0] != size:
            continue
        if len(word) == 1:
            if not raymatch(prev, right):
                continue
            rays = [neg(edges[i])]
        elif len(word) == 2:
            if not dot(prev, right).overlaps(cos[word[1]]):
                continue
            rays = [prev]
        elif len(word) == 3:
            rays = tips(prev, right, cos[word[1]], cos[word[2]])
            if rays is None:
                return True
        else:
            return True
        for v in rays:
            next_ray = tuple(x - 2 * cos[word[-1]] * y for x, y in zip(v, right))
            if carry(edges, choices, i + 1, word[-1], next_ray):
                return True
    return False


def chain(edges, sectors):
    choices = [allowed(v, dot(neg(edges[i]), edges[i + 1])) for i, v in enumerate(sectors)]
    if not all(choices):
        return False
    for i, wordlist in enumerate(choices[:-1]):
        if any(len(f) > 2 or not f for f in wordlist):
            continue
        ok = False
        l, r = neg(edges[i]), edges[i + 1]
        for f in wordlist:
            rays = [l] if len(f) == 1 else tips(l, r, cos[f[0]], cos[f[1]])
            if rays is None:
                ok = True
                break
            for v in rays:
                transferred = tuple(x - 2 * cos[f[-1]] * y for x, y in zip(v, r))
                if carry(edges, choices, i + 1, f[-1], transferred):
                    ok = True
                    break
            if ok:
                break
        if not ok:
            return False
    return True


def det(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def link_crosses(a, b, c, d):
    # The alternating minors give the unique signed dependence among
    # four generic rays. Equal positive combinations of disjoint pairs
    # certify an interior crossing of the corresponding minor arcs.
    minor = (det(b, c, d), -det(a, c, d), det(a, b, d), -det(a, b, c))
    for signs in ((1, 1, -1, -1), (-1, 1, 1, -1)):
        signed = [v * s for v, s in zip(minor, signs)]
        if all(v > 0 for v in signed) or all(v < 0 for v in signed):
            return True
    return False


def transfer(v, e, k):
    return tuple(x - 2 * cos[k] * y for x, y in zip(v, e))


def cap_possible(edges, sectors):
    """Join the discrete cap spoke options at successive triangle apices."""
    n = len(sectors)
    edges = edges[:-1]
    fans = [allowed(s, dot(neg(edges[i]), edges[(i + 1) % n])) for i, s in enumerate(sectors)]
    if not all(fans):
        return False
    anchors = []
    for i, choices in enumerate(fans):
        if not all(1 <= len(f) <= 2 for f in choices):
            continue
        l, r = neg(edges[i]), edges[(i + 1) % n]
        states = []
        for f in choices:
            if len(f) == 1:
                states.append((f, r, l))
            else:
                rays = tips(l, r, cos[f[0]], cos[f[-1]])
                if rays is None:
                    break
                states.extend((f, v, v) for v in rays)
        else:
            if not states:
                return False
            anchors.append((i, states))
    if not anchors:
        return True

    def agrees(i, src, j, dst):
        def visit(h, face, v):
            if h == j:
                return face == dst[0][0] and raymatch(v, dst[1])
            r = edges[(h + 1) % n]
            for f in fans[h]:
                if not f:
                    return True
                if f[0] != face:
                    continue
                if len(f) == 1:
                    if not raymatch(v, r):
                        continue
                    rays = [neg(edges[h])]
                elif len(f) == 2:
                    if not dot(v, r).overlaps(cos[f[-1]]):
                        continue
                    rays = [v]
                elif len(f) == 3:
                    rays = tips(v, r, cos[f[1]], cos[f[2]])
                    if rays is None:
                        return True
                elif (h + 1) % n == j:
                    if f[-1] != dst[0][0]:
                        continue
                    other = transfer(dst[1], neg(r), f[-1])
                    if dot(v, other).overlaps(angle_bounds(f[1:-1])):
                        return True
                    continue
                else:
                    return True
                for w in rays:
                    if visit((h + 1) % n, f[-1], transfer(w, r, f[-1])):
                        return True
            return False

        return visit((i + 1) % n, src[0][-1], transfer(src[2], edges[(i + 1) % n], src[0][-1]))

    # Reachability through consecutive anchor states, ending at the same state.
    layers = []
    for k, (i, opts) in enumerate(anchors):
        j, nextopts = anchors[(k + 1) % len(anchors)]
        layer = [{y for y, dst in enumerate(nextopts) if agrees(i, src, j, dst)} for src in opts]
        if not any(layer):
            return False
        layers.append(layer)
    return cycle_closes(layers)


def cycle_closes(layers):
    """One state per vertex, compatible across every cyclic transition."""
    for start in range(len(layers[0])):
        reachable = {start}
        for layer in layers:
            reachable = {y for x in reachable for y in layer[x]}
            if not reachable:
                break
        if start in reachable:
            return True
    return False


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def mul(t, v):
    return tuple(t * x for x in v)


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3] for i in range(3)
    )


def polygon(origin, l, r, n):
    # l,r point to the two adjacent vertices of the regular face.
    points = [origin, add(origin, r)]
    last = r
    prev = neg(l)
    for _ in range(n - 2):
        curr = minus(mul(-2 * cos[n], last), prev)
        points.append(add(points[-1], curr))
        prev, last = last, curr
    return points


def layers(edges, sectors):
    n = len(sectors)
    rim = [(arb(0),) * 3]
    for e in edges[1:n]:
        rim.append(add(rim[-1], e))
    opts = [allowed(s, dot(neg(edges[i]), edges[i + 1])) for i, s in enumerate(sectors)]

    def advance(i, fs, spokes):
        if i == n:
            if fs[-1][-1] == fs[0][0] and raymatch(
                transfer(spokes[-1][-2], edges[n], fs[-1][-1]), spokes[0][1]
            ):
                yield fs, spokes, rim
            return
        ray = transfer(spokes[-1][-2], edges[i], fs[-1][-1])
        right = edges[i + 1]
        for f in opts[i]:
            if not f:
                raise ArithmeticError("empty sector")
            if f[0] != fs[-1][-1]:
                continue
            if len(f) == 1:
                if raymatch(ray, right):
                    yield from advance(i + 1, fs + [f], spokes + [[neg(edges[i]), right]])
            elif len(f) == 2:
                if dot(ray, right).overlaps(cos[f[1]]):
                    yield from advance(i + 1, fs + [f], spokes + [[neg(edges[i]), ray, right]])
            elif len(f) == 3:
                vs = tips(ray, right, cos[f[1]], cos[f[2]])
                if vs is None:
                    raise ArithmeticError("singular sector")
                for v in vs:
                    yield from advance(i + 1, fs + [f], spokes + [[neg(edges[i]), ray, v, right]])
            else:
                raise ArithmeticError("flexible sector")

    l, r = neg(edges[0]), edges[1]
    for f in opts[0]:
        if len(f) == 1:
            yield from advance(1, [f], [[l, r]])
        elif len(f) == 2:
            vs = tips(l, r, cos[f[0]], cos[f[-1]])
            if vs is None:
                raise ArithmeticError("singular anchor")
            for v in vs:
                yield from advance(1, [f], [[l, v, r]])
        else:
            raise ArithmeticError("no discrete anchor")


def faces(fs, spokes, rim):
    polys = []
    for w, rays, p in zip(fs, spokes, rim):
        # The preceding cap polygon has already been constructed at the
        # previous vertex; build the middle polygons and the outgoing one.
        for j in range(1, len(w)):
            polys.append(polygon(p, rays[j], rays[j + 1], w[j]))
    return polys


def pierce(p, q, face):
    normal = cross(minus(face[1], face[0]), minus(face[-1], face[0]))
    a, b = dot(normal, minus(p, face[0])), dot(normal, minus(q, face[0]))
    if not (a > 0 and b < 0 or a < 0 and b > 0):
        return False
    t = a / (a - b)
    hit = add(p, mul(t, minus(q, p)))
    for v, w in zip(face, face[1:] + face[:1]):
        if not dot(normal, cross(minus(w, v), minus(hit, v))) > 0:
            return False
    return True


def intersects(faces):
    for i, face in enumerate(faces):
        for j, other in enumerate(faces):
            if j != i and any(pierce(p, q, face) for p, q in zip(other, other[1:] + other[:1])):
                return True
    return False


def outer_test(fs, sp, rim):
    n = len(fs)
    if min(map(len, fs)) < 2:
        raise ArithmeticError("single first sector")
    polygons = faces(fs, sp, rim)
    verts = list(rim)
    nxt = {}
    for i, rays in enumerate(sp):
        for j, ray in enumerate(rays[1:-1], 1):
            nxt[i, j] = len(verts)
            verts.append(add(rim[i], ray))
    parent = list(range(len(verts)))

    def find(i):
        while parent[i] != i:
            i = parent[i]
        return i

    def join(i, j):
        parent[find(i)] = find(j)

    cycles = []
    for i, w in enumerate(fs):
        k = (i + 1) % n
        for j in range(1, len(w) - 1):
            if w[j] != 3:
                raise ArithmeticError("unhandled interior face")
            cycles.append([i, nxt[i, j + 1], nxt[i, j]])
        a, b = nxt[i, len(w) - 1], nxt[k, 1]
        if w[-1] == 3:
            join(a, b)
            cycle = [i, k, a]
        else:
            cycle = [i, k, b]
            poly = polygons[len(cycles)]
            for pos in poly[3:-1]:
                cycle.append(len(verts))
                parent.append(len(verts))
                verts.append(pos)
            cycle.append(a)
        cycles.append(cycle)
    cycles = [[find(v) for v in f] for f in cycles]
    # Enclosures must be consistent with every incidence used.
    for f, poly in zip(cycles, polygons):
        if len(f) != len(poly) or any(not raymatch(verts[v], pt) for v, pt in zip(f, poly)):
            raise ArithmeticError("inconsistent vertex enclosure")
    nodes = sorted(set(v for f in cycles for v in f))
    if any(raymatch(verts[v], verts[w]) for i, v in enumerate(nodes) for w in nodes[:i]):
        raise ArithmeticError("possible additional identification")
    # Extract exposed edges by incidence, with a connected known fan at each corner.
    directed = {}
    for idx, f in enumerate(cycles):
        for u, v in zip(f, f[1:] + f[:1]):
            if (u, v) in directed:
                raise ArithmeticError("inconsistent face orientations")
            directed[u, v] = idx
    free = {(u, v) for u, v in directed if (v, u) not in directed and (u >= n or v >= n)}
    successors = dict(free)
    if len(successors) != len(free) or not free:
        raise ArithmeticError("nonsimple boundary")
    walk = [min(successors)]
    while successors[walk[-1]] != walk[0]:
        v = successors[walk[-1]]
        if v in walk:
            raise ArithmeticError("repeating boundary")
        walk.append(v)
    if len(walk) != len(free):
        raise ArithmeticError("additional boundary component")
    sectors = []
    edges = []
    for i, v in enumerate(walk):
        u, t = walk[i - 1], walk[(i + 1) % len(walk)]
        edges.append(minus(verts[v], verts[u]))
        known = []
        while True:
            f = cycles[directed[u, v]]
            known.append(len(f))
            u = f[(f.index(v) + 1) % len(f)]
            if u == t:
                break
            if len(known) > len(cycles):
                raise ArithmeticError("nonclosing fan")
        sectors.append(tuple(known))
    return cap_possible(edges + edges[:1], sectors)


def deep_cap_possible(edges, sectors):
    if not cap_possible(edges, sectors):
        return False
    # Start at a known triangle apex (three supplied faces, at most two remaining).
    anchor = next((i for i, w in enumerate(sectors) if len(w) == 3), None)
    if anchor is None:
        return True
    edges = edges[anchor:-1] + edges[:anchor] + [edges[anchor]]
    sectors = sectors[anchor:] + sectors[:anchor]
    for fs, spokes, rim in layers(edges, sectors):
        if not intersects(faces(fs, spokes, rim)) and outer_test(fs, spokes, rim):
            return True
    return False
