"""Recover ordinary generators directly from the equilibrium matrix.

Input is the permanent set of walls and the packets returned by the cover stage.
"""

import balance
from algebra import bit_indices


def equations(host, base, packets):
    """One column per edge on the fully subdivided sphere. Keep its site label."""
    top = base + sum(packets)
    code = host.contract(top, False)
    label = {i: -1 for i in bit_indices(base)}
    for j, m in enumerate(packets):
        for i in bit_indices(m):
            label[i] = j
    darts = list(host.live(top))
    assert len(darts) == len(code)
    tag = [label[host.id[d]] for d in darts]
    assert all(tag[j] == tag[o] for j, (_, _, o) in enumerate(code))
    labels = [tag[j] for j, (_, _, o) in enumerate(code) if j < o]
    assert set(labels) == set(range(-1, len(packets)))
    f, n, rows = balance.matrix(code)
    assert n == len(labels)
    return f, rows, labels


def largest(f, rows, cols):
    """Largest support of a nonnegative dependence on a given column set."""
    cols = set(cols)
    while cols:
        r = [{i: v for i, v in row.items() if i in cols} for row in rows]
        kind, witness = balance._solve(f, max(cols) + 1, [v.copy() for v in r])
        if kind == "positive":
            assert all(f.sign(witness[i]) > 0 for i in cols)
            assert all(f.sign(dot(f, row, witness)) == 0 for row in r)
            break
        pair = {}
        for row, coef in zip(r, witness):
            if coef != f.zero:
                f.axpy(pair, coef, row)
        assert pair and all(f.sign(x) > 0 for x in pair.values())
        cols.difference_update(pair)
    return cols


def dot(f, a, x):
    s = f.zero
    for i, v in a.items():
        s = f.add(s, f.mul(v, x[i]))
    return s


def project(f, rows, free):
    """Eliminate a self-balancing set of mandatory columns by ordinary pivots."""
    pivots = {}
    out = []
    for row in sorted(rows, key=len):
        r = row.copy()
        while any(i in pivots for i in r):
            k = next(i for i in r if i in pivots)
            f.axpy(r, f.neg(r[k]), pivots[k])
        if not r:
            continue
        k = min(r, key=lambda i: (i not in free, i))
        inv = f.inverse(r[k])
        pivots[k] = {i: f.mul(v, inv) for i, v in r.items()}
        if k not in free:
            out.append(pivots[k])
    return out


def rays(f, rows, cols):
    """Intersect the nonnegative orthant with one hyperplane at a time."""
    family = {1 << i: {i: f.one} for i in cols}
    for row in sorted(rows, key=len):
        keep, pos, neg = {}, [], []
        for s, x in family.items():
            w = f.zero
            for i in x.keys() & row.keys():
                w = f.add(w, f.mul(x[i], row[i]))
            if w == f.zero:
                keep[s] = x
            elif f.sign(w) > 0:
                pos.append((s, x, w))
            else:
                neg.append((s, x, w))
        for a, x, u in pos:
            for b, y, v in neg:
                s = a | b
                if any(t != a and t != b and t & s == t for t in family):
                    continue
                z = {i: f.mul(f.neg(v), c) for i, c in x.items()}
                f.axpy(z, u, y)
                assert s not in keep
                keep[s] = z
        family = keep
    return list(family)


def minimal(choices):
    out = []
    for t in sorted(set(choices), key=lambda t: (t.bit_count(), t)):
        if not any(s & t == s for s in out):
            out.append(t)
    return out


def generators(f, rows, labels, trace=None):
    """Project, enumerate positive circuits, then cover required coordinates."""

    def note(**kwargs):
        if trace is not None:
            trace.update(kwargs)

    note(equations=len(rows), labels=labels, field=f.roots)
    cols = set(range(len(labels)))
    old = {i for i in cols if labels[i] == -1}
    hits = largest(f, rows, cols)
    note(forced_zero=sorted(cols - hits))
    if not old <= hits:
        return []
    # The maximal support must contain every edge of each site it meets.
    # We check the individual generators below.
    for site in set(labels) - {-1}:
        group = {i for i, s in enumerate(labels) if s == site}
        assert group <= hits or group.isdisjoint(hits)
    cols = hits
    if cols == old:
        return [0]
    free = largest(f, rows, old)
    rest = cols - free
    reduced = project(f, rows, free)
    ex = rays(f, reduced, rest)
    note(
        balanced=sorted(free),
        residual_mandatory=sorted(old - free),
        projected=reduced,
        rays=[list(bit_indices(s)) for s in ex],
    )
    marks = {i: [] for i in rest}
    for s in ex:
        m = 0
        for i in bit_indices(s):
            if labels[i] >= 0:
                m |= 1 << labels[i]
        for i in bit_indices(s):
            marks[i].append(m)
    mandatory = [0]
    for i in sorted(old - free, key=lambda j: len(marks[j])):
        mandatory = minimal(a | b for a in mandatory for b in marks[i])
    note(minimal_base_covers=mandatory)
    gen = set(mandatory)
    for site in set(labels) - {-1}:
        edges = [i for i in cols - old if labels[i] == site]
        gen.update(minimal(a | b for a in mandatory for i in edges for b in marks[i]))

    # For each generator require every selected edge, including every spoke
    # of a truncation. Sum one admissible ray per edge, then add a positive
    # multiple of the equilibrium on the eliminated permanent edges.
    for g in gen:
        for i in rest:
            if labels[i] == -1 or g >> labels[i] & 1:
                assert any(m & g == m for m in marks[i])
    return sorted(gen)
