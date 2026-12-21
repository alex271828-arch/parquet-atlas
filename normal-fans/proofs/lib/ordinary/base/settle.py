"""Greatest equilibrium support on every normalized drawing."""

from collections import Counter
from pathlib import Path
import sys, json

BASE = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(BASE / "core"), str(BASE / "core")]
import metric, balance
from maps import canon, rings


def maps(file):
    M = Counter()
    with open(file) as fp:
        for line in fp:
            d = list(map(int, line.split()))
            assert d[0] * 3 + 1 == len(d)
            M[canon(tuple(zip(d[1::3], d[2::3], d[3::3])))] += 1
    return M


def drop(c, q):
    k, n, o = zip(*c)
    assert {o[d] for d in q} == q and not any(n[d] in q for d in q)
    m = {n[i] for i in q}
    h = {d: i for i, d in enumerate(d for d in range(len(c)) if d not in q)}
    return canon(
        tuple(
            (3 if d in m else k[d], h[n[n[d]] if n[d] in q else n[d]], h[o[d]])
            for d in h
        )
    )


def support(c):
    """Repeated dual witnesses until all remaining entries can be positive."""
    k, n, o = zip(*c)
    F, m, rows = balance.matrix(c)
    names = [d for d in range(len(c)) if d < o[d]]
    q = optional(c)
    gone = set()
    while True:
        ids = {
            d: i for i, d in enumerate(j for j, t in enumerate(names) if t not in gone)
        }
        A = [{ids[i]: v for i, v in r.items() if i in ids} for r in rows]
        typ, V = balance._solve(F, len(ids), [r.copy() for r in A])
        if typ == "positive":
            assert len(V) == len(ids) and min(map(F.sign, V)) > 0
            for r in A:
                s = F.zero
                for i, v in r.items():
                    s = F.add(s, F.mul(V[i], v))
                assert s == F.zero
            return gone
        assert typ == "obstruction" and len(V) == len(A)
        w = {}
        for a, r in zip(V, A):
            F.axpy(w, a, r)
        assert w and min(map(F.sign, w.values())) > 0
        eliminated = {names[d] for d in ids if ids[d] in w}
        assert eliminated and not eliminated.intersection(gone)
        if not eliminated <= q:
            return None
        gone.update(eliminated)


def optional(c):
    k, n, o = zip(*c)
    tags = {}
    for f in rings([n[j] for j in o]):
        w = tuple(sorted(k[i] for i in f))
        if w in [(3, 6, 6), (4, 6, 6), (5, 6, 6)]:
            for d in f:
                if k[d] == k[n[o[d]]] == 6:
                    tags[d] = w[0]
    marked = {i for i in tags if tags.get(o[i]) == tags[i]}
    assert all(n[d] not in marked for d in marked)
    return marked
