"""Undo optional 566 pairs by exact greatest equilibrium support, including stalls."""

from inventory import canon, rings, ident, summary


def optional(c):
    k, n, o = zip(*c)
    bases = set()
    for f in rings([n[d] for d in o]):
        if sorted(k[i] for i in f) == [5, 6, 6]:
            (d,) = [i for i in f if k[i] == k[n[o[i]]] == 6]
            bases.add(d)
    return {d for d in bases if d < o[d] and o[d] in bases}


def erase(c, D):
    k, n, o = zip(*c)
    deleted = D | {o[i] for i in D}
    change = {n[i] for i in deleted}
    assert not change & deleted and all(k[i] == 6 for i in change | deleted)
    keep = [d for d in range(len(c)) if d not in deleted]
    rank = {d: i for i, d in enumerate(keep)}
    y = tuple(
        (3 if d in change else k[d], rank[n[n[d]] if n[d] in deleted else n[d]], rank[o[d]]) for d in keep
    )
    assert summary(y)["chambers"] + len(D) == summary(c)["chambers"]
    return y


def restore(c, eq, proof=None):
    # A dual row forces its positive columns to vanish in every nonnegative
    # equilibrium. A surviving full positive support dominates all subchoices.
    history = []
    while True:
        b = eq["solve"](c) if proof is None else proof[len(history)]
        assert eq["verify"](c, b)
        history.append(b)
        if b["kind"] == "positive":
            result = canon(c)
            break
        F, m, A = eq["matrix"](c)
        row = {}
        for a, v in zip(A, b["vector"]):
            F.axpy(row, tuple(v), a)
        darts = [d for d, (_, _, t) in enumerate(c) if d < t]
        D = {darts[i] for i, x in row.items() if F.sign(x) > 0}
        assert D
        if not D <= optional(c):
            result = None
            break
        c = erase(c, D)
    if proof is not None:
        assert len(proof) == len(history)
    return result, history
