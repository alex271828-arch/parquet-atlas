"""Construct and replay strict spherical metrics and exact obstructions.

The caller checks the angular map and equilibrium separately. solve(c,seed)
uses optional wall-cosine midpoints numbered by increasing least dart.
verify(c, answer) checks the proof without the seed or any proposal step.
"""

import os
import subprocess
import sys
import tempfile
from functools import cache
from pathlib import Path

if __package__:
    from . import nonunit
    from .collapse import compact, contract
else:
    import nonunit
    from collapse import compact, contract


if not __debug__:
    raise RuntimeError("Metric verification requires Python assertions")

BASE = Path(__file__).resolve().parents[2]
A9 = {3, 4, 5, 6, 8, 10}


sys.path.insert(0,str(BASE / "core"))
import forced, metric
assert Path(metric.__file__).resolve() == BASE / "core/metric.py"
assert forced.metric is metric

def enable_separated():
    metric.propagate = forced.propagate

@cache
def _unit():
    from . import unit_metric
    return unit_metric

@cache
def _links_exe():
    folder = tempfile.TemporaryDirectory()
    exe = Path(folder.name) / "links"
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++20",
            Path(__file__).resolve().parent.parent / "links.cpp",
            "-o",
            exe,
        ],
        check=True,
    )
    return folder, exe


def midpoints(links, ne):
    """Optional local fallback when the caller does not supply midpoints."""
    if not (4 <= len(links) <= 120 and 6 <= ne <= 300):
        return None
    _, exe = _links_exe()
    lines = [f"0 {len(links)} {ne}"]
    for w, e in metric.incoming(links):
        lines.append("".join(chr(48 + t) for t in w) + " " + " ".join(map(str, e)))
    s = subprocess.run(
        [exe], input="\n".join(lines) + "\n", text=True, capture_output=True, check=True
    ).stdout
    _, excluded, _, _, *row = s.split()
    if int(excluded):
        return None
    assert len(row) == ne
    return list(map(float, row))


def _weak_proof(links, seed):
    if seed is None or max(seed) < 0.998:
        return
    # Cutoffs choose only which partitions to propose.
    tried = set()
    for width in (1e-4, 5e-6, 0.002):
        dead = tuple(i for i, t in enumerate(seed) if t >= 1 - width)
        if not dead or dead in tried:
            continue
        tried.add(dead)
        reduced = contract(links, set(dead), metric.C)
        if reduced is None:
            continue
        small, live = compact(reduced)
        try:
            if forced.propagate(small):
                cert = {"kind": "propagated"}
            elif all(set(w) <= A9 for w, _ in small):
                arc = [seed[i] for i in live]
                if len({round(v, 4) for v in arc}) > 28:
                    continue
                fans = metric.incoming(small)
                cert = metric.suggest(fans, arc)
                metric.verify_field(fans, len(live), cert)
                cert = dict(kind="algebraic", **cert)
            else:
                continue
        except _proposal_errors:
            continue
        return {"zero": list(dead), "reduced": cert}


def _verify_weak(c, proof):
    dead = proof["zero"]
    assert all(type(i) == int for i in dead) and dead == sorted(set(dead))
    reduced = contract(metric.surface(c), set(dead), metric.C)
    assert reduced
    links, live = compact(reduced)
    cert = proof["reduced"]
    if cert["kind"] == "propagated":
        assert forced.propagate(links)
    else:
        assert cert["kind"] == "algebraic" and all(set(w) <= A9 for w, _ in links)
        metric.verify_field(metric.incoming(links), len(live), cert)


def _oriented_squares(faces):
    for f in faces:
        if len(f) == 4:
            for v in (f, f[::-1]):
                for i in range(4):
                    yield v[i:] + v[:i]


def _mirror_motif(c):
    """Find the two-square obstruction by incidence, in arbitrary numbering."""
    if not {k for k, _, _ in c} <= {3, 4, 5}:
        return
    unit = _unit()
    t = unit.CoreTopology(c)
    faces, ids = unit.source(t)
    squares = list(_oriented_squares(faces))
    if len(squares) < 16 or len(ids) < 17:
        return
    adj = [set() for _ in ids]
    for f in faces:
        for a, b in zip(f, f[1:] + f[:1]):
            adj[a].add(b)
            adj[b].add(a)
    for perm in unit.dart_actions(t):
        v = [ids.index(t.vid[perm[d]]) for d in ids]
        fixed = {i for i, q in enumerate(v) if i == q}
        if len(fixed) < 3 or any(v[j] != i for i, j in enumerate(v)):
            continue
        half = {i for i, j in enumerate(v) if j in adj[i]}
        for f, x, p, t1 in squares:
            if f not in fixed or p in fixed or x not in half or t1 not in half:
                continue
            if v[x] in (p, t1) or v[t1] == p:
                continue
            for a, u, w, b in squares:
                if u not in fixed or w not in fixed or a in fixed or b in fixed:
                    continue
                if a not in adj[p] & adj[x] or b not in adj[p]:
                    continue
                for y in half & adj[t1] & adj[p] & adj[b]:
                    for l in fixed & adj[x] & adj[a] & adj[u]:
                        for r in fixed & adj[y] & adj[b] & adj[w]:
                            side = [x, p, t1, y, a, b]
                            vertices = [f, l, r, u, w] + side + [v[i] for i in side]
                            if len(set(vertices)) == len(vertices):
                                return vertices


@cache
def _mirror_intervals():
    from flint import ctx

    from . import mirror
    with ctx.workprec(100):
        return mirror.mirror()

def verify(c, result):
    """Return True after replay or raise. An open record proves nothing."""
    status, method, proof = (result[k] for k in ("status", "method", "proof"))
    if status == "open":
        assert method == "unresolved" and proof is None
        return True
    if method in ("propagated", "obstruction", "algebraic"):
        assert status == ("excluded" if method == "obstruction" else "strict")
        assert proof.get("kind") == method
        if method == "algebraic":
            assert metric.verify(c, proof)
        else:
            try:
                ok = forced.propagate(metric.surface(c))
            except metric.Reject:
                assert method == "obstruction"
            else:
                assert ok and method == "propagated"
        return True
    assert status == "excluded"
    if method == "weak":
        _verify_weak(c, proof)
    elif method == "unit":
        m = 3 * len(metric.surface(c)) - 6 - len(proof["flat"])
        if m > len(c) // 2:
            _, _, extra = _unit().verify(c, proof)
            assert extra > 0
        else:
            assert nonunit.verify(_unit(), c, proof)
    elif method == "merged":
        removed, coarse = _merged(c)
        assert removed == proof["removed"]
        sub = proof["obstruction"]
        assert sub["status"] == "excluded" and sub["method"] in ("unit", "mirror")
        assert verify(coarse, sub)
    elif method == "mirror":
        assert proof and _mirror_motif(c) == proof and _mirror_intervals() == 53
    else:
        raise ValueError("unknown proof method")
    return True


def _answer(c, status, method, proof):
    answer = {"status": status, "method": method, "proof": proof}
    verify(c, answer)
    return answer


# A numerical proposal is disposable. Assertion failure in a proposed
# certificate only discards that proposal. No failed test excludes a map.
_proposal_errors = (
    AssertionError,
    ArithmeticError,
    ValueError,
    StopIteration,
    TypeError,
    IndexError,
)


def _merged(c):
    """Remove disjoint bases of paired j66 triangles if all nodes regularize."""
    k, n, o = zip(*c)
    if 6 not in k or not set(k) <= {3, 4, 5, 6}:
        return
    bases = set()
    for f in metric.cycles([n[t] for t in o]):
        if sorted(k[d] for d in f) in ([4, 6, 6], [5, 6, 6]):
            (d,) = [d for d in f if k[d] == k[n[o[d]]] == 6]
            bases.add(d)
    removed = {d for d in bases if o[d] in bases}
    changed = {n[d] for d in removed}
    if not removed or removed & changed:
        return
    if {d for d, t in enumerate(k) if t == 6} != removed | changed:
        return
    keep = [d for d in range(len(k)) if d not in removed]
    index = {d: i for i, d in enumerate(keep)}
    coarse = [
        (
            3 if d in changed else k[d],
            index[n[n[d]] if n[d] in removed else n[d]],
            index[o[d]],
        )
        for d in keep
    ]
    ordered = sorted(d for d in removed if d < o[d])
    if len(metric.surface(coarse)) + len(ordered) != len(metric.surface(c)):
        return
    return ordered, coarse


def _unit_decision(c):
    if all(k <= 5 for k, n, o in c):
        try:
            hint = _unit().seed(c)
            return _answer(c, "excluded", "unit", hint)
        except _proposal_errors:
            pass
        motif = _mirror_motif(c)
        if motif is not None:
            return _answer(c, "excluded", "mirror", motif)


def solve(c, seed=None):
    """Find a checked metric/obstruction or explicitly retain an unresolved map."""
    assert all(k in A9 for k, n, o in c)
    if seed is not None:
        assert len(seed) * 2 == len(c)
        seed = list(map(float, seed))
    try:
        links = metric.surface(c)
        determined = forced.propagate(links)
    except metric.Reject:
        return _answer(c, "excluded", "obstruction", {"kind": "obstruction"})
    if determined:
        return _answer(c, "strict", "propagated", {"kind": "propagated"})

    if any(len(w) == 5 for w, _ in links):
        if seed is not None:
            weak = _weak_proof(links, seed)
            if weak is not None:
                return _answer(c, "excluded", "weak", weak)
        decision = _unit_decision(c)
        if decision is not None:
            return decision
        merged = _merged(c)
        if merged is not None:
            removed, coarse = merged
            obstruction = _unit_decision(coarse)
            if obstruction is not None:
                return _answer(
                    c,
                    "excluded",
                    "merged",
                    {"removed": removed, "obstruction": obstruction},
                )

        if seed is None:
            seed = midpoints(links, len(c) // 2)
            weak = _weak_proof(links, seed)
            if weak is not None:
                return _answer(c, "excluded", "weak", weak)

    try:
        cert = metric.solve(c)
    except _proposal_errors:
        cert = {"kind": "open"}
    if cert["kind"] == "algebraic":
        return _answer(c, "strict", "algebraic", cert)
    if seed is not None and len({round(v, 4) for v in seed}) <= 28:
        try:
            cert = metric.suggest(metric.incoming(links), seed)
            return _answer(c, "strict", "algebraic", dict(kind="algebraic", **cert))
        except _proposal_errors:
            pass
    return _answer(c, "open", "unresolved", None)
