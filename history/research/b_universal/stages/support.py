"""Can a reduced angular map support a B? Necessary conditions only.

Usage: call phase.install() once, then viable(code). No inverse maps are
built. The later geometric certificates establish sufficiency separately.
"""
from census import CoreTopology, bevels, phase
from fold_test import tri
from length_test import feasible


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
            for d, value in zip(s, (tri(a,b,c), tri(b,c,a), tri(c,a,b))):
                fixed[t.twin[d]] = value

    columns = {}
    pentagons = []
    n = start
    for s in t.stars:
        word = tuple(t.label[d] for d in s)
        if word == (3,)*5:
            if any(d in fixed and fixed[d] != tri(6,6,5) for d in s):
                continue
            pentagons.append(range(n, n+5))
            columns.update(zip(s, pentagons[-1]))
            n += 5
        elif len(s) == 4 and word[:2] == word[2:] and min(word) == 3 and max(word) <= 5:
            if any(d in fixed and fixed[d] != tri(6,max(word),6) for d in s):
                continue
            for d, e in zip(s[:2], s[2:]):
                if t.label[d] == 3:
                    columns[d] = columns[e] = n
                    n += 1

    # The short sides of a rectangular bevel are equal.
    for d in bevels.sites(code):
        for h in (d, t.twin[d]):
            corner = t.follow[t.twin[t.follow[h]]]
            assert t.label[corner] == 3 and corner not in columns
            columns[corner] = n
        n += 1
    return columns, pentagons, n


def marks(t, cut, pentagons):
    """All but one old 3 on a B precursor must be cut. The last 3
    may instead come from a closed contact at an inserted wheel.
    """
    wheel = {i for p in pentagons for i in p}
    for f in t.faces:
        if t.label[f[0]] not in (3,6):
            continue
        acute = [d for d in f if t.label[d] == 3]
        free = [d for d in acute if d not in cut]
        if len(free) > 1:
            continue
        ids = {cut[d] for d in acute if d in cut}
        if free or ids & wheel:
            yield frozenset(ids), frozenset()
        if not free:
            for i in ids:
                yield frozenset(ids-{i}), frozenset({i})


def equations(t, edge, cut, pentagons, n):
    """Close the small faces in the original map, adding a cut length
    to each side incident to the affected corner. Close the five possible
    wheel sides as a pentagon. Omit all faces above six as a relaxation.
    """
    rows = []
    pentagon = phase.lengths._coefficients((5,)*5)
    for f in t.faces:
        word = tuple(t.label[d] for d in f)
        if word[0] > 6:
            continue
        if word[0] in (4,5):
            terms = phase.lengths._coefficients(word)
        else:
            x, y = 1, 0
            directions = []
            for d in f:
                directions.append(((x,0), (y,0)))
                for _ in range(6 // t.label[t.follow[d]]):
                    x, y = -y, x+y
            assert (x,y) == (1,0)
            terms = zip(*directions)
        for coefficients in terms:
            row = []
            for d, (a,b) in zip(f, coefficients):
                row.append((edge[min(d,t.twin[d])], a, b))
                for end in (d, t.follow[d]):
                    if end in cut:
                        row.append((cut[end], a, b))
            rows.append(row)
    for p in pentagons:
        for coefficients in pentagon:
            rows.append([(j,a,b) for j,(a,b) in zip(p,coefficients)])

    # As in length_test.matrix, multiply by 1 and tau, tau^2 = 1 - tau.
    dim = 2 if t.pentagons or pentagons else 1
    cols = [[[0]*(dim*len(rows)) for _ in range(dim)] for _ in range(n)]
    for i,row in enumerate(rows):
        for j,a,b in row:
            cols[j][0][dim*i] += a
            if dim == 2:
                cols[j][0][2*i+1] += b
                cols[j][1][2*i] += b
                cols[j][1][2*i+1] += a-b
    return cols


def viable(code):
    """One exact base test. Unused corrections may vanish independently.

    Require every old length positive. Where two restored tips meet, or
    a tip meets a 566 end, subtract a common small epsilon from all five
    side corrections of each restored tip and add it to its five radii.
    This leaves every corrected length unchanged and clears all contacts.
    The marked acute corners retain their strict correction signs.
    """
    t = CoreTopology(code)
    old = (d for d,e in enumerate(t.twin) if d < e)
    edge = {d:i for i,d in enumerate(old)}
    cut, wheels, n = slots(t, code, len(edge))
    choices = set(marks(t, cut, wheels))
    if not choices:
        return False
    cols = equations(t, edge, cut, wheels, n)
    required = set(edge.values())
    if len(choices) > 1 and not feasible(cols, required, set()):
        return False
    return any(feasible(cols, required | yes, no) for yes,no in sorted(choices,
               key=lambda z: (len(z[1]), len(z[0]), sorted(z[0]), sorted(z[1]))))
