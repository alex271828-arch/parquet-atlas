"""Screen unmarked maps without assuming ordinary positive lengths.

The five-word tests cover links, corrected length support and unit-metric
recognition on the equiangular subalphabet. A rejection needs a certificate
or an exhaustive replay. A failed numerical fit never rejects a map.
"""

from collections import Counter
from hashlib import sha256
import gzip
from itertools import product
import json
from math import cos, isfinite, pi, sin
from multiprocessing import get_context
import subprocess
import numpy as np
from scipy.optimize import least_squares

from reduction import (
    CoreTopology,
    StarCache,
    base,
    dart_actions,
    dump_maps,
    fans_of,
    feasible,
    five,
    has_z,
    links,
    load_maps,
    phase,
    sites,
    tri,
    valid,
)
import unit_metric


def model(t):
    """Obtain a symmetric numerical seed, then verify the complete link system."""
    fans, n = fans_of(t)
    group = list(dart_actions(t))
    # An automorphism on corners acts on the underlying undirected
    # edges by the unordered pair of its endpoints.
    index = {
        tuple(sorted((t.vid[d], t.vid[e]))): i
        for i, (d, e) in enumerate((d, e) for d, e in enumerate(t.twin) if d < e)
    }
    which = []
    for v, w in index:
        which.append(min(index[tuple(sorted((t.vid[g[v]], t.vid[g[w]])))] for g in group))
    reps = sorted(set(which))
    ids = [reps.index(x) for x in which]
    tests = {(w, tuple(ids[e] for e in q)) for w, q in fans}

    def rot(k):
        x = pi - 2 * pi / int(k)
        return np.array([[cos(x), -sin(x), 0.0], [sin(x), cos(x), 0.0], [0.0, 0.0, 1.0]])

    blocks = [[(rot(a), q[i]) for i, a in enumerate(w)] for w, q in sorted(tests)]

    def residual(x):
        mats = [np.array([[1.0, 0.0, 0.0], [0.0, cos(y), -sin(y)], [0.0, sin(y), cos(y)]]) for y in x]
        res = []
        for seq in blocks:
            m = np.eye(3)
            for r, j in seq:
                m = m @ mats[j] @ r
            res.extend((m - np.eye(3)).ravel())
        return np.array(res)

    ans = least_squares(
        residual, [0.7] * len(reps), bounds=(0, pi), max_nfev=200, ftol=1e-13, gtol=1e-13, xtol=1e-13
    )
    if np.max(np.abs(ans.fun)) > 1e-8:
        return None
    seed = [cos(ans.x[j]) for j in ids]
    cert = links.suggest(fans, seed)
    return cert, links.verify(fans, n, cert)


def slots(t, code, start):
    """Column of the correction at each cuttable acute corner.

    A cut forces the same scaled hinge on all rays at a split or wheel.
    Compare only rays fixed by a trivalent neighbour. A missing test
    permits extra candidates, as does allowing both diagonals at 3333.
    """
    fixed = {}
    for s in t.stars:
        if len(s) == 3:
            a, b, c = map(t.label.__getitem__, s)
            for d, value in zip(s, (tri(a, b, c), tri(b, c, a), tri(c, a, b))):
                fixed[t.twin[d]] = value

    columns = {}
    pentagons = []
    n = start
    for s in t.stars:
        word = tuple(t.label[d] for d in s)
        if word == (3,) * 5:
            if any(d in fixed and fixed[d] != tri(6, 6, 5) for d in s):
                continue
            pentagons.append(range(n, n + 5))
            columns.update(zip(s, pentagons[-1]))
            n += 5
        elif len(s) == 4 and word[:2] == word[2:] and min(word) == 3 and max(word) <= 5:
            if any(d in fixed and fixed[d] != tri(6, max(word), 6) for d in s):
                continue
            for d, e in zip(s[:2], s[2:]):
                if t.label[d] == 3:
                    columns[d] = columns[e] = n
                    n += 1

    # The short sides of a rectangular bevel are equal.
    for d in sites(code):
        for h in (d, t.twin[d]):
            corner = t.follow[t.twin[t.follow[h]]]
            assert t.label[corner] == 3 and corner not in columns
            columns[corner] = n
        n += 1
    return columns, pentagons, n


def face_signs(t, face, edge, cut, tips, ends):
    """List the possible signs seen by one triangular-grid face.

    Each zero side joins two active wheel tips or an active tip to
    an existing 566 end.  At a tip both sides may vanish independently.
    """
    sides = {d: edge[min(d, t.twin[d])] for d in face}
    choices = sorted({cut[d] for d in face if d in cut})
    for signs in product((False, True), repeat=len(choices)):
        active = {i for i, present in zip(choices, signs) if present}
        clipped = {d for d in face if cut.get(d) in active}
        wheels = clipped & tips
        contacts = [
            d
            for d in face
            if (d in wheels and t.follow[d] in wheels | ends) or (t.follow[d] in wheels and d in ends)
        ]
        for zeros in product((False, True), repeat=len(contacts)):
            gone = {d for d, zero in zip(contacts, zeros) if zero}
            # Each zero side contributes one 3 in place of the
            # outgoing 6 at its start and the incoming 6 at its end.
            word = []
            for d in face:
                if d in clipped:
                    if t.prev[d] not in gone:
                        word.append(6)
                    word.append(3 if d in gone else 6)
                elif t.prev[d] not in gone:
                    word.append(3 if d in gone else t.label[d])
            if len(word) not in (3, 4):
                continue
            assert sorted(word) in ([3, 3, 3], [3, 3, 6, 6])
            yes = active | {sides[d] for d in face if d not in gone}
            no = set(choices) | set(sides.values())
            yield frozenset(yes), frozenset(no - yes)


def consistent(cols, clauses):
    """Choose a support satisfying every local sign condition.

    Each clause is an OR of pairs (required positive, required zero).
    Consequences common to all remaining alternatives can be imposed
    immediately. A negative linear feasibility test discards the branch.
    """

    def visit(yes, no, pending):
        while True:
            if yes & no:
                return False
            new_yes, new_no = set(), set()
            rest = []
            for clause in pending:
                options = [(p - yes, q - no) for p, q in clause if not (p & no or q & yes)]
                if not options:
                    return False
                if (set(), set()) in options:
                    continue
                new_yes.update(frozenset.intersection(*(p for p, q in options)))
                new_no.update(frozenset.intersection(*(q for p, q in options)))
                rest.append(options)
            if not new_yes and not new_no:
                break
            yes, no, pending = yes | new_yes, no | new_no, rest
        if not feasible(cols, yes, no):
            return False
        if not rest:
            return True
        chosen = min(rest, key=len)
        rest.remove(chosen)
        return any(visit(yes | p, no | q, rest) for p, q in chosen)

    return visit(set(), set(), clauses)


def viable(code):
    """Test the sign conditions of all five words in the original map."""
    t = CoreTopology(code)
    old = (d for d, e in enumerate(t.twin) if d < e)
    edge = {d: i for i, d in enumerate(old)}
    # First try setting every correction to zero. Without a trapezoid,
    # assigning all permanent sides length one closes every face. Otherwise
    # verify strict feasibility of the uncorrected equations. Only a success
    # can decide a case here. A failure still needs the full support test.
    if not has_z(t) or feasible(
        phase.equations(t, edge, {}, [], len(edge)), set(edge.values()), set()
    ):
        return True
    cut, wheels, n = slots(t, code, len(edge))
    wheel_cols = {i for p in wheels for i in p}
    tips = {d for d, i in cut.items() if i in wheel_cols}
    ends = {
        d for s in t.stars if sorted(t.label[h] for h in s) == [5, 6, 6] for d in s if t.label[d] == 6
    }

    empty = frozenset()
    clauses = []
    for p in wheels:
        clauses.append([(empty, frozenset(p)), (frozenset(p), empty)])
    for s in t.stars:
        if len(s) == 4 and all(d in cut for d in s):
            # At 3333 at most one diagonal can be present.
            clauses.append([(empty, frozenset([cut[d]])) for d in s[:2]])

    for f in t.faces:
        if t.label[f[0]] in (4, 5):
            permanent = frozenset(edge[min(d, t.twin[d])] for d in f)
            clauses.append([(permanent, empty)])
        else:
            clauses.append(list(face_signs(t, f, edge, cut, tips, ends)))
    return consistent(phase.equations(t, edge, cut, wheels, n), clauses)


def _interval(proc, fans, n):
    """The worker returns None only if every box is proved impossible."""
    proc.stdin.write(f"1 {len(fans)} {n}\n")
    for w, edges in fans:
        proc.stdin.write(w + " " + " ".join(map(str, edges)) + "\n")
    proc.stdin.flush()
    row = proc.stdout.readline().split()
    if len(row) < 4 or row[0] != "1" or int(row[2]) < 1 or int(row[3]) < 0:
        raise RuntimeError("Invalid reply to --links")
    if row[1] == "1" and len(row) == 4:
        return None
    seed = list(map(float, row[4:]))
    if row[1] != "0" or len(seed) != n or not all(map(isfinite, seed)):
        raise RuntimeError("Incomplete link proposal")
    return seed


def _weak(fans, n, cache, proc):
    # A proved weak link system with a flat edge rules out strictness by
    # spherical sign comparison. The cache only proposes exact witnesses.
    try:
        guess = cache.predict(fans, n)
        if guess is not None and guess[1]:
            return "flat", guess[0]
    except (ValueError, AssertionError, ArithmeticError, StopIteration):
        guess = None
    start = _interval(proc, fans, n)
    if start is None:
        return "interval", None
    if guess is None and max(start) > 0.999:
        try:
            cert, flat = cache.solve(fans, start)
            if flat:
                return "flat", cert
        except (ValueError, AssertionError, ArithmeticError, StopIteration):
            pass
    return None, None


def _decide(code, cache, proc, recorded):
    """Fresh and replay decisions on one reduced map.

    On replay, proofs in the record replace every numerical search for
    witnesses. The C++ interval test and exact sign constraints are rerun.
    """
    t = CoreTopology(code)
    assert five(t) and all(3 <= len(s) <= 5 for s in t.stars)
    assert base(code) == code
    if not valid(t):
        return "local", None

    fans, n = fans_of(t)
    if recorded is None:
        tag, proof = _weak(fans, n, cache, proc)
    elif recorded[0] == "flat":
        tag, proof = recorded
    else:
        tag, proof = ("interval" if _interval(proc, fans, n) is None else None), None
    if tag == "flat":
        assert links.verify(fans, n, proof)
    if tag:
        return tag, proof

    # A base need not itself have ordinary positive lengths. Include the
    # correction variables on the two banks of each permitted cut.
    if not viable(code):
        return "support", None
    if 6 in t.label:
        # Pending a strict link and an actual development to a PP.
        return "mixed", None

    if recorded is None:
        try:
            proposal = model(t)
        except (ValueError, AssertionError, ArithmeticError, StopIteration):
            proposal = None
        if proposal is None:
            tag, proof = "unit", unit_metric.seed(code)
        else:
            proof, flat = proposal
            tag = "flat" if flat else "strict"
    else:
        tag, proof = recorded
    if tag == "unit":
        unit_metric.verify(code, proof)
    elif tag in ("strict", "flat"):
        assert bool(links.verify(fans, n, proof)) == (tag == "flat")
    else:
        raise ValueError("Invalid equiangular verdict")
    return tag, proof


def _batch(task):
    binary, cases, decide = task
    cache = StarCache()
    # Each process handles a fixed consecutive range with an initially
    # empty cache. Changing the number of processes preserves this order.
    results = []
    with subprocess.Popen(
        [binary, "--links"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
        encoding="ascii",
    ) as proc:
        for code, recorded in cases:
            digest = sha256(repr(code).encode("ascii")).hexdigest()
            if recorded is not None:
                assert len(recorded) == 3 and recorded[0] == digest
            tag, proof = decide(code, cache, proc, recorded[1:] if recorded is not None else None)
            row = [digest, tag, proof]
            if recorded is not None and recorded != row:
                raise ValueError(f"Certificate mismatch for {digest}")
            results.append(row)
        proc.stdin.close()
        if proc.wait() or proc.stdout.read():
            raise RuntimeError("Unexpected --links worker termination or output")
    return results


def _run(search_path, recognition_path, workers, binary, replay, decide=_decide):
    if not __debug__:
        raise RuntimeError("Do not disable certificate assertions")
    codes = sorted(load_maps(search_path / "raw.json.gz"))
    if not codes or workers < 1:
        raise ValueError("Positive map and worker counts required")
    certificates = recognition_path / "certificates.jsonl.gz"
    bases = recognition_path / "bases.json.gz"
    counts = recognition_path / "screen.json"
    if replay:
        with gzip.open(certificates, "rt", encoding="ascii") as stream:
            records = [json.loads(line) for line in stream]
        if any(not isinstance(r, list) for r in records):
            raise ValueError("Invalid certificate entry")
    else:
        recognition_path.mkdir(exist_ok=True, parents=True)
        records = [None] * len(codes)
    cases = list(zip(codes, records, strict=True))
    tasks = [(binary, cases[i : i + 512], decide) for i in range(0, len(codes), 512)]
    with get_context("spawn").Pool(min(workers, len(tasks))) as pool:
        rows = [r for batch in pool.imap(_batch, tasks) for r in batch]
    chosen = {c for c, (_, tag, _) in zip(codes, rows, strict=True) if tag in ("strict", "mixed", "screened")}
    report = dict(raw=len(codes), outcomes=dict(Counter(r[1] for r in rows)), selected=len(chosen))
    if replay:
        if chosen != load_maps(bases) or json.loads(counts.read_text(encoding="ascii")) != report:
            raise ValueError("Screening output disagrees with the verified certificates")
    else:
        with certificates.open("wb") as f:
            with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as stream:
                for row in rows:
                    stream.write(
                        (
                            json.dumps(row, sort_keys=True, allow_nan=False, separators=(",", ":"))
                            + "\n"
                        ).encode("ascii")
                    )
        dump_maps(bases, chosen)
        counts.write_bytes((json.dumps(report, sort_keys=True, indent=2) + "\n").encode("ascii"))
    return report


def select(search_path, recognition_path, workers, binary):
    """Produce a prospective list from the unmarked angular maps."""
    return _run(search_path, recognition_path, workers, binary, False)


def verify(search_path, recognition_path, workers, binary):
    """Replay every decision from the generated angular maps and witnesses."""
    return _run(search_path, recognition_path, workers, binary, True)
